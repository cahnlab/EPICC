"""Threads and memory for the coordinate sort in align_chip.

align_chip pipes the aligner into samtools and sorts the stream. `samtools
sort -m` is per sort thread: the sort holds up to threads x -m in memory
before it spills, and it fills that buffer while the aligner, with its index
loaded, is still running. So the sort gets what the job's memory leaves after
the aligner, all in MB as Snakemake's mem_mb is:

    bowtie2 = BOWTIE2_MARGIN x index files
    chromap = index + FASTA (chromap loads both) + CHROMAP_FIXED_MB
              + CHROMAP_THREAD_MB per thread
    sort    = (mem_mb - aligner - PIPE_MB) / SORT_OVERHEAD

PIPE_MB is the samtools stages ahead of the sort. samtools' resident memory
runs above the -m it is given (samtools 1.23, 3M reads: 1.3x at 1 thread x
200M, 1.1x at 4 x 200M and 8 x 100M, which confirms the total is threads x
-m), hence SORT_OVERHEAD.

chromap runs with --low-mem. Without it, chromap keeps every mapping in
memory until the end: about 1.4 kB per read pair over its index (chromap
0.3.2, 8 threads: 2.4 GB at 0.1M simulated S. pombe pairs, 7.7 GB at 2.4M,
15.4 GB at 9.6M; on hg38, 18.5 GB at 0.2M real pairs, 25.3 GB at 4.2M). With
it, chromap spills mappings to temporary files once its buffer fills, and
the peak levels off: 8.3 GB at 9.6M pombe pairs, 7.8 / 8.3 / 9.5 GB at 2 /
8 / 16 threads; 23.0 GB on hg38 at 4.2M. The output is the same. The spill
files, in the job's $TMPDIR, peak at about the size of chromap's SAM output,
some 0.5 kB per read pair.

The sort is split over as many threads as get at least MIN_THREAD_MIB each
(samtools' default -m, 768 MiB), never more than the job's threads. samtools
reads `-m 768M` as MiB, so the budget is converted. When even one thread
can't have MIN_THREAD_MIB the sort runs on one thread at MIN_THREAD_MIB:
below that it spills a temp file every few hundred MB, and the job is
under-sized anyway, which sort_note says. Before the index exists (DAG
building, dry-runs) its size counts as 0; Snakemake evaluates params again
when the job runs.
"""

import os

BOWTIE2_MARGIN = 1.5
CHROMAP_FIXED_MB = 7000
CHROMAP_THREAD_MB = 200
PIPE_MB = 1000
SORT_OVERHEAD = 1.3
MIN_THREAD_MIB = 768
MB_PER_MIB = 2**20 / 1e6


def path_mb(path):
    """Size in MB of a file, or of the files under a directory; 0 if missing."""
    if os.path.isfile(path):
        return os.path.getsize(path) / 1e6
    total = 0
    for root, _, files in os.walk(path):
        for name in files:
            try:
                total += os.path.getsize(os.path.join(root, name))
            except OSError:
                pass
    return total / 1e6


def sort_plan(mem_mb, threads, aligner_mb):
    """(sort threads, per-thread -m in MiB) for a job of mem_mb and threads,
    aligner_mb being what runs beside the sort (aligner and pipe), in MB."""
    budget = (mem_mb - aligner_mb) / SORT_OVERHEAD / MB_PER_MIB
    n = int(min(threads, budget // MIN_THREAD_MIB))
    if n < 1:
        return 1, MIN_THREAD_MIB
    return n, int(budget // n)


def aligner_mb(threads, index, fasta=None):
    """What runs beside the sort in align_chip, in MB: index is bowtie2's
    directory or chromap's file; fasta is given for chromap only."""
    if fasta is None:
        return BOWTIE2_MARGIN * path_mb(index) + PIPE_MB
    return (path_mb(index) + path_mb(fasta) + CHROMAP_FIXED_MB
            + CHROMAP_THREAD_MB * threads + PIPE_MB)


def align_sort_plan(mem_mb, threads, index, fasta=None):
    """sort_plan for align_chip (see aligner_mb)."""
    return sort_plan(mem_mb, threads, aligner_mb(threads, index, fasta))


def sort_note(mem_mb, threads, index, fasta=None):
    """The line align_chip logs about its sort, with a warning when the job's
    memory leaves the sort less than one thread at MIN_THREAD_MIB."""
    aligner = aligner_mb(threads, index, fasta)
    n, per = sort_plan(mem_mb, threads, aligner)
    note = (f"samtools sort: {n} threads x {per}M (mem_mb {int(mem_mb)}, "
            f"aligner and pipe about {int(aligner)} MB)")
    if n * per * MB_PER_MIB * SORT_OVERHEAD > mem_mb - aligner:
        note += (f"\nWARNING: align_chip's mem_mb ({int(mem_mb)}) leaves the "
                 f"sort less than {MIN_THREAD_MIB}M after the aligner; the "
                 f"job may run out of memory. Give align_chip at least "
                 f"{int(aligner + MIN_THREAD_MIB * MB_PER_MIB * SORT_OVERHEAD) + 1} "
                 f"MB: set-resources in your profile, or, in a run without "
                 f"a cluster profile, a machine or SLURM allocation with that "
                 f"much memory, since epicc caps every job's mem_mb at it.")
    return note
