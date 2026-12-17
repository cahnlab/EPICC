#!/usr/bin/env python3
"""Copy a report out of the sample cache with the pipeline's sample names in
it.

    name_report.py SRC DST OLD=NEW [OLD=NEW ...]      (DST - : standard output)

Steps in the sample cache know a sample only by its UID, and name their read
files generically (trim__R1.fastq.gz, final.bam), so their reports name the
UID or nothing: a FastQC page is titled trim__R1.fastq.gz for every replicate,
and fastp's and Bismark's reports give cache paths. The results tree gets a
copy with each OLD replaced by NEW (the UID by the sample's name, a cache file
name by the name it had before the cache), never a link.

Every occurrence of each OLD is replaced, the longest first, in one pass, so
a replacement is never itself rewritten. The file is read as bytes: HTML,
JSON and text reports alike, whatever their encoding. DST is written beside
itself and renamed into place, so an existing link at DST (a results tree
from before the copies) is replaced, never written through into the cache.

A report read from the sample cache may name a UID the sample had before a
uid_prefix_length change (uid_rename.py renames the folders, not what the
tools wrote in them): the manifest's former_uids beside that cache are
replaced as their current UID is.
"""
import json
import os
import re
import sys


def pairs_from(args):
    """[(OLD, NEW)] from OLD=NEW arguments; OLD may not be empty."""
    pairs = []
    for arg in args:
        old, sep, new = arg.partition("=")
        if not sep or not old:
            raise ValueError(f"expected OLD=NEW with a non-empty OLD, got {arg!r}")
        pairs.append((old, new))
    return pairs


def substitute(data, pairs):
    """`data` (bytes) with every OLD of `pairs` replaced by its NEW."""
    table = {old.encode(): new.encode() for old, new in pairs}
    if not table:
        return data
    pattern = re.compile(b"|".join(re.escape(k) for k in sorted(table, key=len, reverse=True)))
    return pattern.sub(lambda m: table[m.group(0)], data)


def former_pairs(src, pairs):
    """(former UID, NEW) for each OLD of `pairs` that the manifest of the
    sample cache holding `src` lists in former_uids (an older UID length)."""
    parts = os.path.abspath(src).split(os.sep)
    if "sample_cache" not in parts:
        return []
    root = os.sep.join(parts[:len(parts) - 1 - parts[::-1].index("sample_cache")]) or os.sep
    try:
        with open(os.path.join(root, ".epicc", "manifest.json")) as fh:
            former = json.load(fh).get("former_uids", {})
    except (OSError, ValueError, AttributeError):
        return []
    return [(f, new) for old, new in pairs for f in former.get(old, []) if f != old]


def name_report(src, dst, pairs):
    pairs = list(pairs) + former_pairs(src, pairs)
    with open(src, "rb") as fh:
        data = fh.read()
    if dst == "-":
        sys.stdout.buffer.write(substitute(data, pairs))
        sys.stdout.buffer.flush()
        return
    tmp = f"{dst}.{os.getpid()}.tmp"
    with open(tmp, "wb") as fh:
        fh.write(substitute(data, pairs))
    os.replace(tmp, dst)


def main(argv):
    if len(argv) < 3:
        sys.exit("usage: name_report.py SRC DST OLD=NEW [OLD=NEW ...]")
    try:
        pairs = pairs_from(argv[2:])
    except ValueError as e:
        sys.exit(f"name_report.py: {e}")
    name_report(argv[0], argv[1], pairs)


if __name__ == "__main__":
    main(sys.argv[1:])
