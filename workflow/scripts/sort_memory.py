"""Threads and memory for the coordinate sort in align_chip.

align_chip pipes the aligner into samtools and sorts the stream. `samtools
sort -m` is per sort thread: the sort holds up to threads x -m in memory
before it spills, and it fills that buffer while the aligner, with its index
loaded, is still running. So the sort gets what the job's memory leaves after
the aligner:

    aligner = ALIGNER_MARGIN x (index files, plus the FASTA for chromap,
              which loads the reference too) + PIPE_MB for the samtools
              stages ahead of the sort
    sort    = (mem_mb - aligner) / SORT_OVERHEAD, since samtools' resident
              memory runs above the -m it is given (samtools 1.23,
              3M reads: 1.3x at 1 thread x 200M, 1.1x at 4 x 200M and
              8 x 100M, which confirms the total is threads x -m)

split over as many threads as get at least MIN_THREAD_MB each (samtools'
default -m), never more than the job's threads. When even one thread can't
have MIN_THREAD_MB the sort runs on one thread at MIN_THREAD_MB: below that
it spills a temp file every few hundred MB, and the job is under-sized
anyway. Before the index exists (DAG building, dry-runs) its size counts as 0;
Snakemake evaluates params again when the job runs.
"""

import os

ALIGNER_MARGIN = 1.5
PIPE_MB = 1000
SORT_OVERHEAD = 1.3
MIN_THREAD_MB = 768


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
    """(sort threads, per-thread -m in MB) for a job of mem_mb and threads."""
    budget = (mem_mb - aligner_mb) / SORT_OVERHEAD
    n = int(min(threads, budget // MIN_THREAD_MB))
    if n < 1:
        return 1, MIN_THREAD_MB
    return n, int(budget // n)


def align_sort_plan(mem_mb, threads, index, fasta=None):
    """sort_plan for align_chip: index is bowtie2's directory or chromap's
    file; fasta is given for chromap only."""
    loaded = path_mb(index) + (path_mb(fasta) if fasta else 0)
    return sort_plan(mem_mb, threads, ALIGNER_MARGIN * loaded + PIPE_MB)
