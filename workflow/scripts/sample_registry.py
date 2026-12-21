"""Sample registration: a stable UID per sample, from its input data (step 2
of dev/docs/sample-uid-cache.md).

A sample's UID is derived from what its Read_files point at, never from its
name, so renaming a level or regrouping samples leaves it unchanged. Each
input is probed cheaply (no download) and the probe is kept in a manifest,
``<output_dir>/.epicc/manifest.json``; a later run probes only what is new.

  SRA accession   keyed on the accession. ENA's filereport (MD5s, sizes,
                  read count, layout) is recorded, not keyed: ENA and
                  fasterq-dump give different bytes for one run, so an
                  MD5 key would flip with the download route.
  Public S3       keyed on the object's ETag and size (content-derived).
  HTTP(S)         keyed on the URL and size; ETag and Last-Modified are
                  recorded (an ETag from a generic server is opaque, e.g.
                  Apache's inode-size-mtime).
  Local file      keyed on its content: the BLAKE2b hash of the whole file
                  (tier 2), so a moved, copied or remounted file keeps its
                  UID and changed content gets a new one. Each file is read
                  once; it is read again only when its real path, size or
                  mtime changes. hash_local_inputs: false keys it on its
                  real path and size instead (a moved mtime at the same size
                  is then only reported).

R1/R2 order counts; the order of '+'-merged parts does not. The digest is
the SHA-256 of those keys in lowercase Crockford base32, and the UID is ``s``
followed by its first ``uid_prefix_length`` characters (``s7k2m9qhx``): no
case to fold, no character that could start an option, and never read as a
number. The full digest is kept. Two samples whose different digests
share a UID stop registration (raise uid_prefix_length); a changed
uid_prefix_length renames the UID tree in place (uid_rename.py).

The UID names the sample's directory in the per-sample cache (sample_cache.py). Stdlib only, so
``epicc register`` can run it without snakemake.
"""

import datetime
import fcntl
import hashlib
import http.client
import json
import os
import re
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

try:                                    # as scripts.sample_registry (Snakefile)
    from .sample_sheet import SRA_ACCESSION, s3_uri_to_https
    from .uid_rename import RenameError, mark_run, pending, rename_plan, rename_uids
except ImportError:                     # by path (epicc register, tests)
    from sample_sheet import SRA_ACCESSION, s3_uri_to_https
    from uid_rename import RenameError, mark_run, pending, rename_plan, rename_uids

SCHEMA = 1
KEY_VERSION = 1
MODES = ("on", "offline", "off")
DEFAULT_PREFIX = 8
MANIFEST = os.path.join(".epicc", "manifest.json")

TIMEOUT = 20          # seconds per request
ATTEMPTS = 3          # per request, backoff 1 s, 2 s
WORKERS = 8           # parallel remote probes, and parallel hashes
HASH_ALGORITHM = "blake2b"
HASH_CHUNK = 8 << 20  # bytes read at a time (hashlib drops the GIL on these)
HASH_NOTE_BYTES = 1 << 30   # say so before hashing at least this much
USER_AGENT = "epicc-registration"

ENA_URL = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
           "&result=read_run&format=tsv"
           "&fields=run_accession,fastq_md5,fastq_bytes,read_count,library_layout")
NCBI_URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            "?db=sra&retmode=json&term={acc}%5BAccession%5D")


class RegistrationError(Exception):
    """Registration cannot finish; the message lists every cause."""


class ProbeError(RegistrationError):
    """An input could not be probed, or (offline) was never probed: the
    failures sample_registration: off would get past."""


# --- settings -----------------------------------------------------------------

def registration_settings(config):
    """(mode, prefix_length) from the options, or RegistrationError."""
    mode = str(config.get("sample_registration", "on")).lower()
    if mode in ("true", "false"):        # YAML on/off are booleans
        mode = "on" if mode == "true" else "off"
    if mode not in MODES:
        raise RegistrationError(
            f"sample_registration must be one of {', '.join(MODES)}; got {mode!r}")
    prefix = config.get("uid_prefix_length", DEFAULT_PREFIX)
    if not isinstance(prefix, int) or isinstance(prefix, bool) or not 6 <= prefix <= DIGEST_CHARS:
        raise RegistrationError(
            f"uid_prefix_length must be a whole number from 6 to {DIGEST_CHARS}; got {prefix!r}")
    return mode, prefix


def hash_setting(config):
    """hash_local_inputs as a boolean (default true), or RegistrationError."""
    value = config.get("hash_local_inputs", True)
    if value is None:
        return True
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ("true", "yes", "on", "1"):
        return True
    if text in ("false", "no", "off", "0"):
        return False
    raise RegistrationError(f"hash_local_inputs must be true or false; got {value!r}")


def manifest_path(output_dir):
    return os.path.join(output_dir, MANIFEST)


# --- the inputs of one sample ---------------------------------------------------

def kind(token):
    if SRA_ACCESSION.match(token):
        return "sra"
    if token.startswith("s3://"):
        return "s3"
    if token.startswith(("http://", "https://")):
        return "http"
    return "local"


def components(read_files):
    """Read_files as a list of components, each a list of mates (R1[, R2])."""
    return [[m.strip() for m in part.split(",") if m.strip()]
            for part in read_files.split("+") if part.strip()]


def location(token):
    """Where a token's probe is kept: the real path for a local file."""
    return os.path.realpath(token) if kind(token) == "local" else token


# --- network ------------------------------------------------------------------

def _request(url, method="GET", headers=None, read=True):
    """(status, headers, body) with retries on network errors, 429 and 5xx.
    Other HTTP errors come back as their status, not an exception."""
    hdrs = {"User-Agent": USER_AGENT, **(headers or {})}
    last = None
    for attempt in range(ATTEMPTS):
        if attempt:
            time.sleep(2 ** (attempt - 1))
        req = urllib.request.Request(url, method=method, headers=hdrs)
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
                body = resp.read() if read else b""
                return resp.status, resp.headers, body
        except urllib.error.HTTPError as e:
            if e.code == 429 or e.code >= 500:
                last = f"HTTP {e.code}"
                continue
            return e.code, e.headers, b""
        except (urllib.error.URLError, TimeoutError, OSError,
                http.client.HTTPException) as e:
            # HTTPException: a connection dropped mid-response (IncompleteRead,
            # BadStatusLine), which is not an OSError
            last = str(getattr(e, "reason", e)) or type(e).__name__
    raise RegistrationError(f"could not reach {url}: {last}")


def _size_from(headers):
    rng = headers.get("Content-Range") or ""
    m = re.search(r"/(\d+)\s*$", rng)
    if m:
        return int(m.group(1))
    if rng:                 # "bytes 0-0/*": a ranged reply of unknown total;
        return None         # its Content-Length is the range's, not the file's
    length = headers.get("Content-Length")
    return int(length) if length and length.isdigit() else None


def probe_url(url):
    """HEAD, or a one-byte ranged GET where HEAD is refused or gives no size."""
    status, headers, _ = _request(url, "HEAD", read=False)
    size = _size_from(headers) if status < 400 else None
    if status in (403, 405, 501) or (status < 400 and size is None):
        status, headers, _ = _request(url, "GET", {"Range": "bytes=0-0"}, read=False)
        size = _size_from(headers) if status < 400 else None
    if status >= 400:
        raise RegistrationError(f"{url}: HTTP {status}")
    return {
        "size": size,
        "etag": (headers.get("ETag") or "").strip('"') or None,
        "last_modified": headers.get("Last-Modified"),
        "version_id": headers.get("x-amz-version-id"),
    }


def probe_sra(acc):
    """ENA filereport, then NCBI if ENA has no record of the run."""
    rec = {"accession": acc}
    ena_error = None
    try:
        status, _, body = _request(ENA_URL.format(acc=acc))
        rows = body.decode().splitlines() if status == 200 else []
        if len(rows) > 1:
            fields = dict(zip(rows[0].split("\t"), rows[1].split("\t")))
            rec.update(
                method="ena-filereport",
                fastq_md5=[x for x in fields.get("fastq_md5", "").split(";") if x],
                fastq_bytes=[int(x) for x in fields.get("fastq_bytes", "").split(";") if x],
                read_count=int(fields["read_count"]) if fields.get("read_count", "").isdigit() else None,
                library_layout=fields.get("library_layout") or None,
            )
            return rec
    except RegistrationError as e:
        ena_error = str(e)
    status, _, body = _request(NCBI_URL.format(acc=acc))
    count = 0
    if status == 200:
        try:
            count = int(json.loads(body)["esearchresult"]["count"])
        except (ValueError, KeyError):
            count = 0
    if count:
        rec.update(method="ncbi-esearch", ena=ena_error or "no ENA record")
        return rec
    raise RegistrationError(f"{acc}: no such run at ENA or NCBI")


# --- probes -------------------------------------------------------------------

def hash_file(path):
    """Hex BLAKE2b-256 of a file's content."""
    h = hashlib.blake2b(digest_size=32)
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(HASH_CHUNK)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def content_key(content_hash):
    return f"local:{HASH_ALGORITHM}:{content_hash}"


def _hashed(rec):
    return str(rec.get("key", "")).startswith(f"local:{HASH_ALGORITHM}:")


def probe(token):
    """The probe record of one input, with its identity key."""
    k = kind(token)
    if k == "local":
        path = os.path.realpath(token)
        try:
            st = os.stat(path)
        except OSError as e:
            raise RegistrationError(f"{token}: {e.strerror}")
        return {"kind": k, "method": "stat", "path": path, "size": st.st_size,
                "mtime": int(st.st_mtime), "mtime_ns": st.st_mtime_ns,
                "key": f"local:{path}:{st.st_size}"}
    if k == "sra":
        rec = probe_sra(token)
        return {"kind": k, **rec, "key": f"sra:{token}"}
    url = s3_uri_to_https(token)
    rec = probe_url(url)
    if k == "s3":
        if not rec["etag"]:
            raise RegistrationError(f"{token}: S3 returned no ETag")
        key = f"s3:{rec['etag']}:{rec['size']}"
    else:
        key = f"http:{url}:{rec['size'] if rec['size'] is not None else 'unknown'}"
    return {"kind": k, "method": "head", "url": url, **rec, "key": key}


CROCKFORD = "0123456789abcdefghjkmnpqrstvwxyz"
DIGEST_CHARS = 52  # 256 bits in 5-bit characters, padded to 260
UID_LETTER = "s"


def _base32(digest):
    """Lowercase Crockford base32 of a 32-byte digest, most significant first."""
    n = int.from_bytes(digest, "big") << (5 * DIGEST_CHARS - 8 * len(digest))
    return "".join(CROCKFORD[(n >> (5 * i)) & 31] for i in reversed(range(DIGEST_CHARS)))


def uid_for(digest, prefix):
    return UID_LETTER + digest[:prefix]


def sample_digest(keys_by_component):
    """Full digest of a sample from its inputs' keys (component -> mates)."""
    parts = sorted(
        hashlib.sha256("\n".join(mates).encode()).hexdigest()
        for mates in keys_by_component)
    payload = json.dumps({"v": KEY_VERSION, "components": parts}, separators=(",", ":"))
    return _base32(hashlib.sha256(payload.encode()).digest())


# --- manifest -----------------------------------------------------------------

def _now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def load_manifest(path):
    if not os.path.exists(path):
        return {"schema": SCHEMA, "sources": {}, "samples": {}}
    with open(path) as fh:
        data = json.load(fh)
    if data.get("schema") != SCHEMA:
        raise RegistrationError(
            f"{path}: manifest schema {data.get('schema')!r}, this EPICC reads {SCHEMA}")
    data.setdefault("sources", {})
    data.setdefault("samples", {})
    return data


def _write_atomic(path, data):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


def collisions(samples, prefix):
    """Lines describing UIDs shared by different full digests."""
    by_uid = {}
    for sid, entry in samples.items():
        by_uid.setdefault(uid_for(entry["digest"], prefix), []).append((sid, entry))
    lines = []
    for uid, entries in sorted(by_uid.items()):
        if len({e["digest"] for _, e in entries}) > 1:
            lines.append(f"UID {uid} is shared by samples with different inputs:")
            lines += [f"  {sid}: {e['read_files']} (digest {e['digest']})"
                      for sid, e in entries]
    if lines:
        lines.append(f"Raise uid_prefix_length (now {prefix}) in the options file.")
    return lines


# --- registration -------------------------------------------------------------

def probe_declared(token):
    """A probe without the network: a local file is still looked at, an SRA
    run keeps its usual key, a URL or S3 object is keyed on the string.
    Records are marked "declared" so that a later run under on probes them."""
    k = kind(token)
    if k == "local":
        return probe(token)
    if k == "sra":
        return {"kind": k, "method": "declared", "key": f"sra:{token}"}
    return {"kind": k, "method": "declared", "key": f"declared:{s3_uri_to_https(token)}"}


def register(sheet, output_dir, mode="on", prefix=DEFAULT_PREFIX, probe_fn=probe,
             write=True, hash_local=True, workdir=None, log=None, rename=True):
    """Register the samples of a sheet in output_dir's manifest.

    sheet: (Sample_ID, Read_files, Read_layout) tuples, one per sample.
    Returns (uids, notes): Sample_ID -> UID, and lines worth printing.
    Raises RegistrationError naming every input that could not be registered.

    mode off uses no network: inputs already in the manifest keep their
    records, and a URL or S3 object never probed is keyed on its string
    (probe_declared), so its UID differs from the one on gives; a later run
    under on probes it. A local input that has gone missing keeps the record
    it was registered with (a note says so); only a missing file that was
    never registered is an error.

    hash_local: key local files on their content (hash_file), in every mode.
    A file is hashed when first seen and again only when its real path, size
    or mtime has changed since; log (a callable) is told before a large
    batch. False keys them on real path and size.

    A uid_prefix_length other than the manifest's renames the UID tree, the
    links into it and Snakemake's records in workdir (default: the current
    directory) and every working directory the manifest lists (workdirs: each
    run that may rename records its own) before the new length is written
    (uid_rename.py); a lock in any of them stops it. With
    rename=False (dry-runs, which run beside live runs) nothing is renamed:
    a note says what the next run renames, and the UIDs, and the length
    written, stay the manifest's, unless they collide, when the new UIDs are
    returned and the manifest is not written.

    write=False (cluster jobs, which parse the Snakefile again) returns the
    UIDs the main process stored, without looking at any input, so a job can
    never disagree with the plan it runs in. A sample the manifest lacks is
    worked out without the network, and nothing is written.
    """
    path = manifest_path(output_dir)
    manifest = load_manifest(path)
    sheet = sorted({(s, r, l) for s, r, l in sheet})
    if not write:
        stored = manifest["samples"]
        if manifest.get("uid_prefix_length") == prefix and all(
                sid in stored and stored[sid].get("read_files") == rf and stored[sid].get("uid")
                for sid, rf, _ in sheet):
            return {sid: stored[sid]["uid"] for sid, _, _ in sheet}, []
        if mode == "on":
            mode = "offline"
    if mode == "off":
        probe_fn = probe_declared
    known = manifest["sources"]

    tokens = {t for _, rf, _ in sheet for comp in components(rf) for t in comp}
    # Local files are looked at again (a stat is free) except by a cluster job
    # for a file the manifest holds; remote inputs when not probed before, or
    # (under on) only declared by an off run.
    def needed(t):
        old = known.get(location(t))
        if kind(t) == "local":
            return write or old is None
        return old is None or (mode == "on" and old.get("method") == "declared")
    todo = sorted(t for t in tokens if needed(t))
    errors, notes, probes = [], [], {}
    remote = [t for t in todo if kind(t) != "local"]
    if mode == "offline" and remote:
        raise ProbeError(
            "sample_registration is offline, but these inputs were never registered:\n"
            + "\n".join(f"  {t}" for t in remote)
            + "\nRegister them where the network is reachable (epicc register), "
              "or set sample_registration: off.")

    def run(t):
        try:
            return t, probe_fn(t), None
        except (RegistrationError, ValueError) as e:
            return t, None, str(e)

    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for t, rec, err in pool.map(run, todo):
            loc = location(t)
            old = known.get(loc)
            if rec is None:
                if kind(t) == "local" and old is not None:
                    # Raw inputs are often deleted once a run has used them;
                    # the outputs made from them still need their UID.
                    notes.append(f"{loc} is missing; using the record it was "
                                 "registered with.")
                    continue
                errors.append(err)
                continue
            if old and old.get("kind") == "local":
                # Nanoseconds: a rewrite within the second it was registered
                # in must still be hashed again.
                same = (old.get("size"), old.get("mtime_ns")) == (rec["size"], rec["mtime_ns"])
                if same and _hashed(old) == hash_local:
                    continue                     # unchanged: nothing to record
                if (not hash_local and not same and old.get("size") == rec["size"]
                        and old.get("mtime_ns") is not None):
                    notes.append(f"{loc} was modified since it was registered "
                                 "(same size, new mtime); its UID is unchanged "
                                 "(hash_local_inputs is off, so its content was "
                                 "not checked).")
            rec["probed"] = _now()
            probes[loc] = rec
    if errors:
        raise ProbeError("Sample inputs could not be registered:\n"
                                + "\n".join(f"  {e}" for e in sorted(errors)))
    if hash_local:
        _hash_locals(probes, known, notes, log)

    sources = {**known, **probes}
    now = _now()
    # Different files with the same bytes are one input (one UID, one
    # download and alignment), which is right for copies of one file and
    # wrong for a FASTQ pasted under a second name: say so.
    by_content = {}
    for t in sorted(tokens):
        rec = sources.get(location(t)) or {}
        if kind(t) == "local" and _hashed(rec):
            by_content.setdefault(rec["key"], set()).add(location(t))
    for locs in sorted(sorted(v) for v in by_content.values() if len(v) > 1):
        notes.append("These files have the same content, so the samples reading them "
                     "share one UID and one alignment (right for copies of one file, "
                     "not for a file given twice by mistake): " + ", ".join(locs))
    entries = {}
    for sid, rf, layout in sheet:
        comps = components(rf)
        keys = [[sources[location(t)]["key"] for t in comp] for comp in comps]
        digest = sample_digest(keys)
        lay = {sources[location(c[0])].get("library_layout") for c in comps} - {None}
        want = {"PE": "PAIRED", "SE": "SINGLE"}.get(layout)
        if want and lay and lay != {want}:
            notes.append(f"{sid}: Read_layout is {layout}, ENA lists the run as "
                         f"{'/'.join(sorted(lay))}.")
        entries[sid] = {"read_files": rf, "read_layout": layout, "digest": digest,
                        "inputs": [[location(t) for t in comp] for comp in comps]}

    if not write:
        lines = collisions(entries, prefix)
        if lines:
            raise RegistrationError("\n".join(lines))
        return {sid: uid_for(e["digest"], prefix) for sid, e in entries.items()}, []

    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".lock", "w") as lock:
        fcntl.lockf(lock, fcntl.LOCK_EX)
        current = load_manifest(path)      # another run may have written since
        before = dict(current["samples"])
        here = os.path.abspath(workdir or os.getcwd())
        old_prefix = current.get("uid_prefix_length")
        current["sources"].update(probes)
        changed = bool(probes)
        keep_file = False                   # a dry-run whose current UIDs collide
        for sid, e in entries.items():
            old = current["samples"].get(sid)
            same = old is not None and old["digest"] == e["digest"]
            if old is not None and not same:
                notes.append(f"{sid}: its inputs changed, so it has a new UID.")
            e["registered"] = old["registered"] if same else now
            if old is None or {**old, "uid": None} != {**e, "uid": None}:
                changed = True
            current["samples"][sid] = e
        lines = collisions(current["samples"], prefix)
        if lines:
            raise RegistrationError("\n".join(lines))
        # Every digest ever given a UID here: a sample another sheet still
        # uses may have been overwritten under its Sample_ID since, and its
        # folder must be renamed too. The plan takes those given before this
        # call (a digest new here has no folder under the old length); the
        # record takes all of them.
        given = set(current.get("sample_digests", [])) | {e["digest"] for e in before.values()}
        seen = given | {e["digest"] for e in current["samples"].values()}
        if sorted(seen) != current.get("sample_digests"):
            current["sample_digests"] = sorted(seen)
            changed = True
        # A rename stopped part-way (Ctrl-C, a killed job) left the tree under
        # two lengths: it is finished, or undone, or taken on to a third, from
        # both, whatever the length asked for now. It is taken up from the
        # digests it started from: the manifest it wrote already holds the
        # samples of that run, and one that collided under the old length
        # (the reason for most renames) has no folder to rename.
        stopped = current.get("renaming")
        if stopped:
            given = set(stopped["digests"])
        lengths = set(stopped["from"]) | {stopped["to"]} if stopped else {old_prefix}
        lengths.discard(None)
        use = prefix
        if lengths and lengths != {prefix}:
            users = {}
            for sid, e in current["samples"].items():
                users.setdefault(e["digest"], []).append(sid)
            try:
                plan = rename_plan({d: users.get(d, []) for d in given},
                                   sorted(lengths), prefix, UID_LETTER)
                if rename:
                    def begin():
                        current["renaming"] = {"from": sorted(lengths), "to": prefix,
                                               "digests": sorted(given)}
                        for e in current["samples"].values():
                            e["uid"] = uid_for(e["digest"], old_prefix)
                        _write_atomic(path, current)
                    notes += rename_uids(output_dir, plan, here,
                                         current.get("workdirs", []), begin=begin)
            except (RenameError, OSError) as e:
                raise RegistrationError(str(e))
            if rename:
                _rekey_uids(current, plan)
                current.pop("renaming", None)
                changed = True
            else:
                left = len(pending(output_dir, plan))
                if stopped:
                    keep_file = True
                    how = (f"names of length {prefix} (a rename to "
                           f"{stopped['to']} was stopped part-way)")
                elif collisions(current["samples"], old_prefix):
                    keep_file = True        # write nothing the run must redo
                    how = "the new names (the current ones collide)"
                else:
                    use = old_prefix
                    how = "the current names"
                notes.append(
                    f"uid_prefix_length is {prefix}, the UID tree's "
                    f"{'/'.join(map(str, sorted(lengths)))}: the next run that is not "
                    f"a dry-run (or epicc register) renames {left} folder(s) in "
                    f"{os.path.join(output_dir, 'sample_cache')}; this one plans with "
                    f"{how}.")
        for e in current["samples"].values():
            e["uid"] = uid_for(e["digest"], use)
        current["uid_prefix_length"] = use
        current["schema"] = SCHEMA
        # The working directories whose Snakemake records name this tree, for
        # a later rename's lock check and record rewrite.
        if rename and os.path.realpath(here) not in {
                os.path.realpath(w) for w in current.get("workdirs", [])}:
            current["workdirs"] = sorted(current.get("workdirs", []) + [here])
            changed = True
        if (changed or use != old_prefix) and not keep_file:
            _write_atomic(path, current)
        # Left while the manifest is locked, so no rename can start between
        # this registration and the run's own Snakemake lock.
        mark_run(output_dir, use)
    new = sorted(loc for loc in probes if loc not in known)
    if new:
        notes.insert(0, f"Registered {len(new)} new input{'s' if len(new) != 1 else ''} "
                        f"in {path}")
    return {sid: current["samples"][sid]["uid"] for sid in entries}, notes


def _hash_locals(probes, known, notes, log):
    """Key each local probe on its content hash (read in parallel)."""
    jobs = sorted((loc, rec) for loc, rec in probes.items() if rec.get("kind") == "local")
    if not jobs:
        return
    total = sum(rec.get("size") or 0 for _, rec in jobs)
    if log and total >= HASH_NOTE_BYTES:
        log(f"Hashing {len(jobs)} local input{'s' if len(jobs) != 1 else ''} "
            f"({total / 1e9:.1f} GB, {HASH_ALGORITHM}); each file is read once.")

    def one(job):
        try:
            return hash_file(job[0]), None
        except OSError as e:
            return None, f"{job[0]}: {e.strerror or e}"
    errors = []
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for (loc, rec), (digest, err) in zip(jobs, pool.map(one, jobs)):
            if err:
                errors.append(err)
                continue
            old = known.get(loc) or {}
            rec.update(key=content_key(digest), content_hash=digest,
                       hash_algorithm=HASH_ALGORITHM)
            if old.get("content_hash") and old["content_hash"] != digest:
                notes.append(f"{loc} has new content since it was registered; "
                             "samples reading it get a new UID.")
    if errors:
        raise RegistrationError("Local inputs could not be read:\n"
                                + "\n".join(f"  {e}" for e in errors))


def _rekey_uids(manifest, plan):
    """uid_samples under the new UIDs; former_uids: new UID -> old ones."""
    users = manifest.get("uid_samples", {})
    former = manifest.setdefault("former_uids", {})
    for old, new in sorted(plan.items()):
        if old in users:
            users[new] = sorted(set(users.pop(old)) | set(users.get(new, [])))
        history = (set(former.pop(old, [])) | set(former.get(new, [])) | {old}) - {new}
        former[new] = sorted(history)
    if not former:
        manifest.pop("former_uids")


def sheet_rows(samples):
    """(Sample_ID, Read_files, Read_layout) per sample of a sample DataFrame
    (genome-exploded rows collapse: inputs do not depend on the genome)."""
    cols = samples[["Sample_ID", "Read_files", "Read_layout"]].drop_duplicates()
    return [tuple(str(v) for v in row) for row in cols.itertuples(index=False)]
