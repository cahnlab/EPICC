"""The JASPAR motif database tomtom compares discovered motifs against.

Each genome takes its own database, ``genomes.<G>.jaspar_db``:

- ``auto`` (default; blank or absent too): the JASPAR group of the genome's
  taxonomy. ``resolve_jaspar_group`` reads the lineage of the NCBI TaxId that
  ``resolve_taxid`` already finds for GO, and :func:`group_from_lineage`
  picks the group; a lineage in none of them gets the all-taxa collection.
- a group (:data:`GROUPS`, or ``all`` for the all-taxa collection): JASPAR's
  CORE non-redundant MEME file of that group, downloaded once into
  ``{genome_dir}/JASPAR/`` and shared by every genome of the group.
- a URL: downloaded into ``{genome_dir}/JASPAR/`` under :func:`url_file_name`.
- a local path: used as given.

The release is pinned (:data:`PINNED_RELEASE`) unless ``jaspar_pin_release``
is false, in which case the main process reads the latest one from JASPAR's
API at startup (the newest whose group files are all there) and records it in
``{output_dir}/.epicc/jaspar_release.json`` for the cluster jobs, which never
query. While another run holds a lock the record is left as it is, so a
validate or dry-run started beside a run never changes the release under its
jobs. A release is part of the file name, so a new one reruns the tomtom step
of every motif analysis on a group database.

Stdlib only: imported by the Snakefile, the ``epicc`` CLI and the tests, and
run as a script by ``resolve_jaspar_group`` and the download rules.
"""

import hashlib
import json
import os
import re
import sys
import urllib.request

PINNED_RELEASE = "2026"

# JASPAR 2026's CORE groups and the NCBI TaxId whose descendants each covers.
GROUPS = {
    "plants": 33090,        # Viridiplantae
    "fungi": 4751,          # Fungi
    "insects": 50557,       # Insecta
    "nematodes": 6231,      # Nematoda
    "urochordates": 7712,   # Tunicata
    "vertebrates": 7742,    # Vertebrata
}
ALL = "all"
AUTO = "auto"

BASE_URL = "https://jaspar.elixir.no/download/data/{release}/CORE/"
RELEASES_API = "https://jaspar.elixir.no/api/v1/releases/?format=json"

# The plant file the repo used to ship as the default (top-level jaspar_db):
# an options file copied from an older release still names it.
LEGACY_SHIPPED = "data/JASPAR2024_CORE_plants_non-redundant_pfms_meme.txt"


def refused_top_level(value):
    """Why the top-level jaspar_db stops the run, and what to write instead."""
    head = ("The top-level jaspar_db is gone: each genome now takes its own "
            "database, genomes.<GENOME>.jaspar_db (default auto, the JASPAR group "
            "of the genome's taxonomy).")
    text = "" if value is None else str(value).strip()
    if text in ("", LEGACY_SHIPPED):
        return (f"{head} Remove jaspar_db from the options file"
                + (f"; {LEGACY_SHIPPED} is no longer shipped, and auto picks "
                   f"plants for a plant genome." if text else "."))
    return (f"{head} Remove the top-level jaspar_db and add, under each genome "
            f"entry that should use it:\n    jaspar_db: \"{text}\"\n"
            f"or pass --jaspar-db {text} for one run.")

# Downloaded file names, as rule wildcards match them.
GROUP_FILE_RE = r"JASPAR\d{4}_CORE_(?:[a-z]+_)?non-redundant_pfms_meme\.txt"
URL_FILE_RE = r"url_[0-9a-f]{10}__[A-Za-z0-9._-]+"


def group_file_name(release, group):
    """JASPAR's own name for a group's CORE non-redundant MEME file."""
    if group == ALL:
        return f"JASPAR{release}_CORE_non-redundant_pfms_meme.txt"
    return f"JASPAR{release}_CORE_{group}_non-redundant_pfms_meme.txt"


def group_url(release, group):
    return BASE_URL.format(release=release) + group_file_name(release, group)


def url_from_group_file(name):
    """The download URL of a :func:`group_file_name`, read back from it."""
    m = re.fullmatch(r"JASPAR(\d{4})_CORE_(?:([a-z]+)_)?non-redundant_pfms_meme\.txt", name)
    if not m:
        raise ValueError(f"not a JASPAR group file name: {name}")
    return BASE_URL.format(release=m.group(1)) + name


def is_url(value):
    return isinstance(value, str) and value.startswith(("http://", "https://"))


def url_file_name(url):
    """'https://x/y/motifs.meme' -> 'url_<10 hex of SHA-1 of the URL>__motifs.meme'.

    The hash keeps two URLs with one basename apart.
    """
    digest = hashlib.sha1(url.encode()).hexdigest()[:10]
    base = os.path.basename(url.split("?", 1)[0].split("#", 1)[0].rstrip("/"))
    base = re.sub(r"[^A-Za-z0-9._-]+", "-", base).strip("-.") or "jaspar.meme"
    return f"url_{digest}__{base}"


def parse_value(value):
    """A jaspar_db value -> (kind, value), kind one of auto, group, url, path.

    A bare word (no '/', no '.') that is no group is an error rather than a
    path: 'plant' is far more likely a misspelt group than a file.
    """
    if value is None:
        return AUTO, None
    text = str(value).strip()
    low = text.lower()
    if low in ("", AUTO, "<auto>"):
        return AUTO, None
    if low in GROUPS or low == ALL:
        return "group", low
    if is_url(text):
        return "url", text
    if "/" not in text and "." not in text:
        raise ValueError(
            f"jaspar_db '{text}' is no JASPAR group: give auto, one of "
            f"{', '.join(list(GROUPS) + [ALL])}, a URL, or a path to a MEME "
            f"motif file (./{text} for a file of that name)")
    return "path", text


def genome_settings(config, strict=True):
    """Each configured genome's jaspar_db as (kind, value), and the warnings.

    The top-level jaspar_db (the setting before it moved into the genome
    entries) is refused, whether or not motifs are on, with the line to
    write instead. A bad genome value is an error when ``strict`` (motifs
    on), else a warning and auto: a run without motif analysis never reads it.
    """
    if "jaspar_db" in config:
        raise ValueError(refused_top_level(config["jaspar_db"]))
    warnings = []
    genomes = config.get("genomes") or {}
    out = {}
    for genome, entry in genomes.items():
        value = (entry or {}).get("jaspar_db") if isinstance(entry, dict) else None
        try:
            out[genome] = parse_value(value)
        except ValueError as e:
            if strict:
                raise ValueError(f"genomes.{genome}.{e}") from None
            warnings.append(f"genomes.{genome}.{e}; ignored, as motifs are off")
            out[genome] = (AUTO, None)
    return out, warnings


def group_from_lineage(taxids):
    """The JASPAR group covering any of these TaxIds, else ALL."""
    ids = {int(t) for t in taxids if str(t).strip().lstrip("-").isdigit()}
    for group, taxid in GROUPS.items():
        if taxid in ids:
            return group
    return ALL


def group_from_report(report):
    """(group, note) from `datasets summary taxonomy taxon` JSON (a dict).

    The lineage is the report's ``parents`` plus the taxon itself. A report
    without one gives ALL, with a note saying why.
    """
    try:
        tax = report["reports"][0]["taxonomy"]
    except (KeyError, IndexError, TypeError):
        return ALL, "the taxonomy lookup returned no report"
    lineage = list(tax.get("parents") or []) + [tax.get("tax_id")]
    group = group_from_lineage(lineage)
    if group == ALL:
        return ALL, (f"TaxId {tax.get('tax_id')} is in none of JASPAR's groups "
                     f"({', '.join(GROUPS)})")
    return group, f"TaxId {tax.get('tax_id')} is in {group}"


def parse_cli(value, genomes=None):
    """--jaspar-db VALUE -> {genome: value}, '*' for every genome.

    'FILE' applies to every genome; 'G1=F1,G2=F2' sets them one by one. A
    piece after a URL that names no genome (``genomes``, when known) or holds
    no valid value is the URL's own query string (``?a=1,b=2``), not a new
    genome.
    """
    text = str(value).strip()
    if not text:
        raise ValueError("--jaspar-db needs a value")
    # Per genome when it starts 'NAME=': a genome name holds no '/' or ':',
    # so a path or a URL with '=' in its query string stays one value.
    if not re.match(r"^[^/:=,]+=", text):
        parse_value(text)
        return {"*": text}
    before = ""
    for part in text.split(","):
        # a piece with no '=' that doesn't continue a URL's query string
        if "=" not in part and "?" not in before:
            raise ValueError(
                f"--jaspar-db: '{part.strip()}' is not GENOME=VALUE; give one value "
                f"for every genome, or GENOME1=VALUE1,GENOME2=VALUE2")
        before += part + ","
    pieces = []
    for part in re.split(r",(?=[^/:=,]*=)", text):
        name, _, val = part.partition("=")
        # Only a URL with a query string can hold ',k=v'; after any other
        # value a piece is a genome, so a misspelt one is reported.
        if pieces and is_url(pieces[-1][1]) and "?" in pieces[-1][1]:
            if genomes is not None:
                continues = name.strip() not in genomes
            else:
                try:
                    parse_value(val.strip())
                    continues = not val.strip()
                except ValueError:
                    continues = True
            if continues:
                pieces[-1][1] += "," + part
                continue
        pieces.append([name, val])
    out = {}
    for name, val in pieces:
        genome, val = name.strip(), val.strip()
        if not genome or not val:
            raise ValueError(
                f"--jaspar-db: '{name}={val}' is not GENOME=VALUE; give one value for "
                f"every genome, or GENOME1=VALUE1,GENOME2=VALUE2")
        if genome in out:
            raise ValueError(f"--jaspar-db: genome '{genome}' given twice")
        parse_value(val)
        out[genome] = val
    return out


def check_meme_file(path):
    """Stop unless ``path`` is a MEME motif file: an HTML error page is never kept."""
    try:
        with open(path, errors="replace") as fh:
            head = fh.read(1 << 20)
    except OSError as e:
        raise ValueError(f"cannot read {path}: {e}") from None
    if not head.lstrip().startswith("MEME version"):
        raise ValueError(f"{path} is not a MEME motif file (no 'MEME version' header)")
    if not re.search(r"^MOTIF\s", head, re.M):
        raise ValueError(f"{path} holds no MOTIF")


def list_releases(fetch=None, timeout=20):
    """Every release year JASPAR's API lists, as strings."""
    if fetch is None:
        def fetch(url):
            req = urllib.request.Request(url, headers={"User-Agent": "epicc"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.load(r)
    years = []
    url = RELEASES_API
    for _ in range(10):  # paged; 11 releases fit in two pages
        page = fetch(url)
        years += [str(r.get("year")) for r in page.get("results", [])
                  if re.fullmatch(r"\d{4}", str(r.get("year")))]
        url = page.get("next")
        if not url:
            break
    if not years:
        raise ValueError("JASPAR's API listed no release")
    return sorted(set(years))


def latest_release(fetch=None, timeout=20):
    """The newest release year JASPAR's API lists, as a string."""
    return list_releases(fetch, timeout)[-1]


def _url_exists(url, timeout=10):
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "epicc"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return 200 <= r.status < 300
    except Exception:
        return False


def release_with_files(releases, exists=None, known=None):
    """The newest of ``releases`` whose every group file (and all-taxa) is there.

    A release can be listed before its files are posted, or rename a group;
    downloading from it would then fail for the genomes of that group.
    ``known`` (the recorded release) was checked when it was recorded, so
    reaching it ends the search without a request; ``all`` stops at the
    first missing file.
    """
    exists = exists or _url_exists
    for release in sorted(releases, reverse=True):
        if release == known:
            return release
        if all(exists(group_url(release, g)) for g in list(GROUPS) + [ALL]):
            return release
    raise ValueError("no JASPAR release lists every group file "
                     f"({', '.join(list(GROUPS) + [ALL])})")


def release_settings(config, record_dir, main=True, needed=True, frozen=False,
                     fetch=None, exists=None):
    """(release, warnings) for this run.

    Pinned (default): PINNED_RELEASE. Unpinned: the main process asks
    JASPAR's API for the newest release with all its group files and records
    it in {record_dir}/jaspar_release.json; cluster jobs (main=False) read
    that file and never query. ``frozen`` (another run holds a lock) leaves
    the record alone: its jobs re-read it, so changing it would hand them a
    database file they never planned. If the API can't be reached the
    recorded release is used, else the pinned one. Not ``needed`` (motifs
    off): no query and no warning, the recorded release if any.
    """
    pin = config.get("jaspar_pin_release", True)
    if pin is None:
        pin = True
    if isinstance(pin, str):
        if pin.strip().lower() not in ("true", "false", "yes", "no", "1", "0"):
            raise ValueError(f"jaspar_pin_release must be true or false; got {pin!r}")
        pin = pin.strip().lower() in ("true", "yes", "1")
    if pin:
        return PINNED_RELEASE, []
    record = os.path.join(record_dir, "jaspar_release.json")
    recorded = None
    try:
        with open(record) as fh:
            recorded = str(json.load(fh)["release"])
    except (OSError, ValueError, KeyError, TypeError):
        pass
    if not main or not needed:
        return recorded or PINNED_RELEASE, []
    warnings = [
        "jaspar_pin_release is false: a new JASPAR release changes the database "
        "file and reruns the tomtom step of every motif analysis. Ignore this if "
        "every genome uses its own file (genomes.<GENOME>.jaspar_db set to a path "
        "or URL)."]
    if frozen:
        # The record is per output directory and the lock per working
        # directory: plan with exactly what this run's jobs will read.
        release = recorded or PINNED_RELEASE
        warnings.append(f"Another run holds a lock here: keeping the recorded JASPAR "
                        f"release, {release}.")
        return release, warnings
    try:
        floor = recorded or PINNED_RELEASE
        listed = list_releases(fetch)
        if recorded and recorded not in listed:
            warnings.append(
                f"The recorded JASPAR release, {recorded}, is no longer listed by JASPAR; "
                f"keeping it. Set jaspar_pin_release: true, or delete "
                f"{record} to take the latest.")
            return recorded, warnings
        release = release_with_files([r for r in listed if r >= floor], exists, known=recorded)
    except Exception as e:  # network, JSON, anything: fall back
        release = recorded or PINNED_RELEASE
        warnings.append(f"Could not read the latest JASPAR release ({e}); using {release}.")
        return release, warnings
    if release != recorded:
        os.makedirs(os.path.dirname(record), exist_ok=True)
        tmp = f"{record}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump({"release": release}, fh)
            fh.write("\n")
        os.replace(tmp, record)
    return release, warnings


def _report_taxonomy(report_file):
    """('ok', taxonomy) / ('unknown', reason) / ('failed', reason) of a report.

    `datasets summary taxonomy taxon` answers a TaxId NCBI doesn't know with
    exit 0 and an ``errors`` entry: a real answer, unlike unreadable output.
    """
    try:
        with open(report_file) as fh:
            report = json.load(fh)
    except (OSError, ValueError) as e:
        return "failed", f"no readable report ({e})"
    try:
        first = report["reports"][0]
    except (KeyError, IndexError, TypeError):
        return "failed", "an empty report"
    if isinstance(first, dict) and "taxonomy" in first:
        return "ok", first["taxonomy"]
    if isinstance(first, dict) and first.get("errors"):
        reasons = "; ".join(str(e.get("reason", e)) for e in first["errors"])
        return "unknown", reasons
    return "failed", "a report without taxonomy"


def _main(argv):
    """`jaspar.py group TAXID_JSON REPORT_JSON OUT_JSON SOURCE` | `jaspar.py check FILE`.

    SOURCE says what the report was looked up from: ``taxid`` (taxid.json's
    TaxId), ``name`` (genus and species, when resolve_taxid found none),
    ``unknown_name`` (NCBI doesn't recognise genus and species) or ``none``
    (neither is set). A failed lookup exits 1 and writes nothing, so the next
    run retries; only a real answer becomes the all-taxa collection.
    """
    if len(argv) == 5 and argv[0] == "group":
        taxid_file, report_file, out_file, source = argv[1:]
        with open(taxid_file) as fh:
            taxid = json.load(fh).get("ncbi_taxid")
        if source == "none":
            group, note = ALL, "the genome has no NCBI TaxId and no genus/species"
        elif source == "unknown_name":
            group, note = ALL, "NCBI does not recognise the genome's genus and species"
        else:
            status, info = _report_taxonomy(report_file)
            if status == "failed":
                print(f"ERROR: the taxonomy lookup returned {info}; rerun, or set "
                      f"genomes.<GENOME>.jaspar_db.", file=sys.stderr)
                return 1
            if status == "unknown" and source == "taxid":
                print(f"ERROR: NCBI does not recognise TaxId {taxid} ({info}). Check "
                      f"genomes.<GENOME>.ncbi_taxid, or set genomes.<GENOME>.jaspar_db.",
                      file=sys.stderr)
                return 1
            if status == "unknown":
                group, note = ALL, f"NCBI does not recognise the genome's genus and species ({info})"
            else:
                group, note = group_from_report({"reports": [{"taxonomy": info}]})
                taxid = info.get("tax_id", taxid)
        if group == ALL:
            print(f"WARNING: {note}: using JASPAR's all-taxa collection. "
                  f"Set genomes.<GENOME>.jaspar_db to choose a group or a file.",
                  file=sys.stderr)
        else:
            print(f"JASPAR group: {group} ({note})")
        with open(out_file, "w") as fh:
            json.dump({"group": group, "ncbi_taxid": taxid, "note": note}, fh)
            fh.write("\n")
        return 0
    if len(argv) == 2 and argv[0] == "check":
        try:
            check_meme_file(argv[1])
        except ValueError as e:
            print(f"ERROR: {e}", file=sys.stderr)
            return 1
        return 0
    print(_main.__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
