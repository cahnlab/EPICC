"""The per-sample UID tree (step 3 of dev/docs/sample-uid-cache.md).

Per-sample work is written under ``<output_dir>/sample_cache/``:

  <UID>/raw__R1.fastq.gz                       download (temp)
  <UID>/<trim digest>/trim__R1.fastq.gz         fastp, its reports and FastQC
  <UID>/<trim digest>/<genome>/<align digest>/  alignment: final.bam and reports
  <UID>/<trim digest>/<genome>/<b…>/<x…>/       mC: Bismark methylation extraction
  <UID>/<genome>/<m…>/<p…>/<c…>/                dmC modBAM: alignment, pileup, CX report
  <UID>/<genome>/<i…>/<c…>/                     dmC bedMethyl: import, CX report

The UID names the input data (sample_registry); a digest names the settings
that change a step's output bytes, so a rename reuses everything and a
changed setting reruns only what it touches. Each digest's settings are
recorded in the manifest, so a directory name can always be explained.
The results tree links into this one (relative links, sample names).
Stdlib only, for ``epicc cache``.
"""

import fcntl
import glob
import hashlib
import json
import os

try:
    from .sample_registry import (_base32, _write_atomic, load_manifest,
                                  manifest_path)
except ImportError:
    from sample_registry import _base32, _write_atomic, load_manifest, manifest_path

TREE = "sample_cache"
DIGEST_LENGTH = 8
DIGEST_VERSION = 1


def settings_digest(letter, settings):
    """letter + 8 base32 characters naming a settings dict (keys sorted)."""
    payload = json.dumps({"v": DIGEST_VERSION, **settings}, sort_keys=True,
                         separators=(",", ":"))
    return letter + _base32(hashlib.sha256(payload.encode()).digest())[:DIGEST_LENGTH]


def tree_dir(output_dir):
    return os.path.join(output_dir, TREE)


def record_digests(output_dir, digests, users=None):
    """Merge {digest: settings} into the manifest, and {uid: Sample_IDs}
    (which samples have used each UID, so `epicc cache status` can name them
    whatever the registration mode); writes only on a change. Two settings
    under one digest is a collision and an error."""
    path = manifest_path(output_dir)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".lock", "w") as lock:
        fcntl.lockf(lock, fcntl.LOCK_EX)
        current = load_manifest(path)
        table = current.setdefault("digests", {})
        changed = False
        for d, settings in sorted(digests.items()):
            old = table.get(d)
            if old is not None and old != settings:
                raise ValueError(f"digest {d} names two settings:\n  {old}\n  {settings}")
            if old is None:
                table[d] = settings
                changed = True
        seen = current.setdefault("uid_samples", {})
        # Only UIDs the manifest holds: a dry-run whose current UIDs collide
        # plans with those of a uid_prefix_length not written yet.
        known = {e.get("uid") for e in current.get("samples", {}).values()}
        for uid, sids in sorted((users or {}).items()):
            if uid not in known:
                continue
            merged = sorted(set(seen.get(uid, [])) | set(sids))
            if merged != seen.get(uid):
                seen[uid] = merged
                changed = True
        if changed:
            _write_atomic(path, current)


def _size(path):
    total = 0
    for root, _, files in os.walk(path):
        for f in files:
            try:
                total += os.lstat(os.path.join(root, f)).st_size
            except OSError:
                pass
    return total


LINKED = "linked"   # in a cache directory: a results link was made to its file

# Results-side links that may point into the cache: every final__ BAM, mC's
# per-replicate CX reports, and dmC's CX reports and aligned modBAMs.
LINK_GLOBS = (os.path.join("*", "mapped", "final__*.bam"),
              os.path.join("mC", "methylcall", "*.CX_report.txt.gz"),
              os.path.join("mC", "dmc", "cx_report__*.CX_report.txt.gz"),
              os.path.join("mC", "dmc", "aligned__*.bam"))


def _linked_targets(results_dir):
    """Real paths of every cache link under results_dir (LINK_GLOBS),
    whichever sheet or analysis made it."""
    out = set()
    for pattern in LINK_GLOBS:
        for f in glob.glob(os.path.join(results_dir, pattern)):
            if os.path.islink(f):
                out.add(os.path.realpath(f))
    return out


def release_cached(entries, results_dir):
    """Delete the cache files behind links Snakemake removed as temp files.

    entries maps a file in the cache (an alignment's final.bam, a CX report)
    to this run's results-side links to it. The file goes, with a .bai beside
    it (logs and reports stay), only when
      - a link to it was made at some point (the link rule leaves the LINKED
        marker in its directory), so a file made by a run that failed before
        linking it is kept for the next run;
      - none of this run's links to it exists any more (keep_final_bams or
        keep_cx_reports false let Snakemake delete them once their consumers
        finished);
      - no other link in results_dir (LINK_GLOBS) points at it, e.g. another
        analysis's, or a renamed sample's old name.
    Returns the files removed.
    """
    removed = []
    elsewhere = None
    for target, paths in sorted(entries.items()):
        if any(os.path.lexists(p) for p in paths):
            continue
        folder = os.path.dirname(target)
        if not os.path.exists(os.path.join(folder, LINKED)):
            continue
        if elsewhere is None:
            elsewhere = _linked_targets(results_dir)
        if os.path.realpath(target) in elsewhere:
            continue
        for f in (target, target + ".bai", os.path.join(folder, LINKED)):
            if os.path.lexists(f):
                os.remove(f)
                if not f.endswith(LINKED):
                    removed.append(f)
    return removed


def _human(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024


def status(output_dir):
    """Lines describing the UID tree: size per UID, the samples that use
    it, and each digest's settings."""
    root = tree_dir(output_dir)
    if not os.path.isdir(root):
        return [f"No UID tree in {output_dir} ({TREE} does not exist)."]
    path = manifest_path(output_dir)
    manifest = load_manifest(path) if os.path.exists(path) else {"samples": {}}
    by_uid = {uid: set(sids) for uid, sids in manifest.get("uid_samples", {}).items()}
    for sid, e in manifest.get("samples", {}).items():
        by_uid.setdefault(e.get("uid"), set()).add(sid)
    digests = manifest.get("digests", {})
    lines, total, seen = [], 0, set()
    for uid in sorted(os.listdir(root)):
        udir = os.path.join(root, uid)
        if not os.path.isdir(udir):
            continue
        size = _size(udir)
        total += size
        names = ", ".join(sorted(by_uid.get(uid, []))) or "(no sample recorded)"
        lines.append(f"{uid}  {_human(size):>9}  {names}")
        for _, dirnames, _ in os.walk(udir):
            dirnames.sort()
            for d in dirnames:
                if d in digests and d not in seen:
                    seen.add(d)
    lines.insert(0, f"{root}: {_human(total)} in {len(lines)} UID(s)")
    if seen:
        lines.append("")
        lines.append("Digests:")
        for d in sorted(seen):
            lines.append(f"  {d}  " + json.dumps(digests[d], sort_keys=True))
    lines.append("")
    lines.append("This tree holds the per-sample data; the results directory links "
                 "into it. Deleting a UID removes its reads, trimming and alignments "
                 "for every sample and run that uses it.")
    return lines
