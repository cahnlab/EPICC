#!/usr/bin/env python3
"""The --mincov for a ShortStack cluster search over some BAMs: the one in
ShortStack's options, unless it gives a cutoff of 0 reads, then the lowest
that gives 1.

ShortStack 4.1.2 sets the cutoff of its de novo cluster search to
round(mincov x reads / 1e6), reads being the primary alignments of its BAM
(merged when there are several), and never raises it to 1
(https://github.com/MikeAxtell/ShortStack/issues/179). Under 500,000 reads at
the default mincov of 1 the cutoff is 0, every base qualifies, and whole
chromosomes come out as clusters. mincov = 1e6 / reads makes it round(1) = 1.

Reads are counted as ShortStack counts them (count_reads): the XW tags of
the primary alignments of a condensed BAM summed, or the primary alignments
of a verbose one. mincov must be above 0 (ShortStack's valid_mincov) but may
be below 1: it is in reads per million.

Usage: shortstack_mincov.py "SHORTSTACK_OPTIONS" BAM [BAM ...]
Prints the --mincov value; says on stderr when it differs from the options'.
"""

import subprocess
import sys

DEFAULT_MINCOV = 1.0   # ShortStack 4.1.2's argparse default (its help says 0.5)


def option_mincov(options):
    """The --mincov value in a ShortStack options string, else the default."""
    tokens = options.split()
    value = None
    for i, tok in enumerate(tokens):
        if tok == "--mincov" and i + 1 < len(tokens):
            value = tokens[i + 1]
        elif tok.startswith("--mincov="):
            value = tok.split("=", 1)[1]
    return DEFAULT_MINCOV if value is None else float(value)


def count_reads(bam):
    """ShortStack's read count of a BAM: XW tags summed over the primary
    alignments of a condensed BAM, else the number of primary alignments."""
    # pipefail: a samtools error must not read as a BAM without XW tags.
    # grep exits 1 on no match (a verbose BAM): `|| true` around it only.
    proc = subprocess.run(
        ["bash", "-o", "pipefail", "-c",
         'samtools view -F 256 "$1" | { grep -o "XW:i:[0-9]\\+" || true; } | sed "s/XW:i://" '
         '| awk \'{s += $1; n++} END {print n + 0, s + 0}\'', "count", str(bam)],
        check=True, capture_output=True, text=True)
    tagged, total = map(int, proc.stdout.split())
    if tagged:
        return total
    proc = subprocess.run(["samtools", "view", "-c", "-F", "256", bam],
                          check=True, capture_output=True, text=True)
    return int(proc.stdout.split()[0])


def cluster_mincov(mincov, reads):
    """mincov, or 1e6 / reads when ShortStack would round the cutoff to 0."""
    if reads <= 0 or round(mincov * (reads / 1e6)) >= 1:
        return mincov
    return 1e6 / reads


def main(argv):
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    given = option_mincov(argv[0])
    reads = sum(count_reads(b) for b in argv[1:])
    mincov = cluster_mincov(given, reads)
    if mincov != given:
        print(f"ShortStack: {reads} reads at --mincov {given:g} make a cluster cutoff of "
              f"{round(given * (reads / 1e6))} reads; clustering with --mincov {mincov!r}, "
              "a cutoff of 1 read", file=sys.stderr)
    print(repr(mincov))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
