#!/usr/bin/env python3
"""Memory of the steps that grow with the genome, from the size of its FASTA.

One request for every genome is too much for a small one or too little for a
large one. The size of the FASTA file, about 1% above the genome's bases for
its line ends, is known before any index is built. Snakemake works the request
out again just before it schedules a job; before the FASTA exists (dry-runs)
it is the step's least. A retry asks for that many times more. Measured peaks,
in bytes per base (B/bp) or per cytosine of the context:

    STAR index, alignment   its index holds about 10 B/bp, and the build needs
                            a little more (human: 31-32 GB)
    Bismark                 one bowtie2 with 1.4 B/bp per process, two
                            processes per --multicore instance (four with
                            --non_directional), and the genome once (ColCEN,
                            132 Mb: 180 MB per process, 0.97 GB at 2
                            instances, 1.73 GB at 4)
    Other index builds,     bowtie2-build 5.6-6.2 (two at once for Bismark),
    aligners                bowtie-build 4.6, chromap 12, mm2plus 11; bowtie2
                            and ShortStack's bowtie hold their index, 2.3 and
                            1.7 on disk when large (40 Mb of human chr21)
    RDS of a CX report      113 per cytosine (ColCEN CHH, 35 million: 4.3 GB)
    DMRs, their calibration 146 per cytosine for four replicates (ColCEN CHH,
                            35 million: 5.4 GB; the calibration 4.1 GB);
                            metilene itself stays under 0.1 GB

DMRcaller (dmr_caller: dmrcaller) was not measured: it keeps 64 GB, or takes
what metilene's driver would if that is more.

Usage: genome_memory.py bismark-instances FASTA MEM_MB MOST OPTIONS...
           the --multicore that MEM_MB has room for, at most MOST
"""

import math
import os
import sys

BASE_MB = 2000
MARGIN = 1.3
STAR_INDEX_BYTES = 12
STAR_ALIGN_BYTES = 10
STAR_ALIGN_MB = 8000          # reads in flight, and samtools sort after it
BOWTIE2_BYTES = 1.5
# step: MB beside the index, bytes per base, and the least it asks for
STEPS = {"bowtie2-build": (BASE_MB, 7, 16000),
         "bismark-build": (BASE_MB, 14, 16000),
         "bowtie-build": (BASE_MB, 6, 32000),
         "chromap-build": (BASE_MB, 13, 16000),
         "bowtie2": (4000, 3.5, 32000),          # with sort_memory.py's margin
         "chromap": (12000, 13, 32000),
         "shortstack": (8000, 2.5, 32000),
         "mm2plus": (8000, 12, 32000)}
CX_ROW_BYTES = 113
# Most cytosines a context can have per base, both strands (ColCEN: 0.046,
# 0.048 and 0.27; genomes with more GC have more).
CONTEXT_SHARE = {"CG": 0.10, "CHG": 0.09, "CHH": 0.35}


def genome_bases(fasta):
    try:
        return os.path.getsize(fasta)
    except OSError:
        return 0


def _request(mb, least, attempt):
    return int(math.ceil(max(least, mb) / 1000) * 1000) * attempt


def step_mem_mb(step, fasta, attempt=1):
    """The index builds and aligners of STEPS."""
    fixed, per_base, least = STEPS[step]
    return _request(fixed + genome_bases(fasta) * per_base / 1e6, least, attempt)


def star_index_mem_mb(fasta, attempt=1):
    return _request(BASE_MB + genome_bases(fasta) * STAR_INDEX_BYTES / 1e6, 16000, attempt)


def star_align_mem_mb(fasta, attempt=1):
    return _request(STAR_ALIGN_MB + genome_bases(fasta) * STAR_ALIGN_BYTES / 1e6, 32000, attempt)


def _instance_mb(bases, options):
    processes = 4 if "--non_directional" in options else 2
    return processes * bases * BOWTIE2_BYTES / 1e6


def bismark_mem_mb(fasta, instances, options, attempt=1):
    bases = genome_bases(fasta)
    return _request(BASE_MB + bases / 1e6 + instances * _instance_mb(bases, options), 32000, attempt)


def bismark_instances(fasta, mem_mb, most, options):
    """How many instances mem_mb has room for: a local run gives a job no more
    than the machine has, and a site profile may ask for less."""
    bases = genome_bases(fasta)
    room = mem_mb - BASE_MB - bases / 1e6
    return max(1, min(most, int(room // max(_instance_mb(bases, options), 1))))


def _cytosines(fasta, context):
    return genome_bases(fasta) * CONTEXT_SHARE[context]


def cx_cache_mem_mb(fasta, context, attempt=1):
    return _request(BASE_MB + _cytosines(fasta, context) * CX_ROW_BYTES * MARGIN / 1e6, 8000, attempt)


def dmr_mem_mb(fasta, context, replicates, caller="metilene", attempt=1):
    per_site = 60 + 30 * replicates
    mb = BASE_MB + _cytosines(fasta, context) * per_site * MARGIN / 1e6
    return _request(mb, 64000 if caller == "dmrcaller" else 8000, attempt)


def main(argv):
    if len(argv) < 4 or argv[0] != "bismark-instances":
        print(__doc__, file=sys.stderr)
        return 2
    fasta, mem_mb, most = argv[1], int(argv[2]), int(argv[3])
    n = bismark_instances(fasta, mem_mb, most, " ".join(argv[4:]))
    if n < most:
        print(f"Running {n} of {most} Bismark instances, what {mem_mb} MB has room for "
              "(align_bismark's mem_mb)", file=sys.stderr)
    print(n)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
