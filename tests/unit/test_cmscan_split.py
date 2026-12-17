"""build_structural_rna_db's thread split, run as the rule's own shell text.

cmscan is replaced by a stub that writes an empty tblout and records the chunk
it was given, its --cpu and the CPUs it may run on; samtools is the real one.
The shell must scan every chunk (a dot-named one too), start the largest
first, give each cmscan as many threads as the memory allows up to the job's
when the job is confined to its cores, and keep the threads' total to the
job's when it sees more CPUs, running as many cmscan at once as
cmscan_slots.awk's model picks; it must merge every chunk's hits, and a
genome with no hit gets an empty FASTA. The
shell takes the lower of mem_mb and the machine's free memory, so a case is
skipped where less is free than its mem_mb. A job's CPUs are set with taskset
here, as SLURM core binding would.
"""
import ast
import os
import random
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflow" / "rules" / "environment_setup.smk"
SLOTS = REPO / "workflow" / "scripts" / "cmscan_slots.awk"

pytestmark = pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools not on PATH")

STUB = r"""#!/usr/bin/env bash
cpu=""; tbl=""
while [[ $# -gt 1 ]]; do
    case "$1" in
        --cpu) cpu=$2; shift ;;
        --tblout) tbl=$2; shift ;;
    esac
    shift
done
printf '#target name\n#-----------\n' > "$tbl"
if [[ -n "${CMSCAN_HITS:-}" ]]; then
    # One hit on bases 101-200 of the chunk's first sequence.
    chrom=$(head -1 "$1" | cut -c2- | cut -d' ' -f1)
    printf '1 5S_rRNA RF00001 %s - - cm 1 100 101 200 + no 1 0.5 0.0 50.0 1e-10 ! *\n' "$chrom" >> "$tbl"
fi
printf '%s\t%s\t%s\n' "$(basename "$1")" "$cpu" "$(nproc)" >> "$CMSCAN_RECORD"
"""


def _shell():
    text = SMK.read_text()
    body = text[text.index("rule build_structural_rna_db:"):]
    body = body[:re.search(r"^rule ", body[1:], re.M).start() + 1]
    start = body.index('shell:\n        """') + len('shell:\n        ')
    return ast.literal_eval(body[start:body.index('"""', start + 3) + 3])


def _genome(tmp_path):
    """Chunks: chrA (1.3 Mb), chrB (1.1 Mb), .chrX (1.0 Mb, dot-named) and a
    bin of two small contigs."""
    rnd = random.Random(1)
    fa = tmp_path / "g.fa"
    with open(fa, "w") as fh:
        for name, size in (("chrB", 1_100_000), ("tiny1", 5_000), (".chrX", 1_000_000),
                           ("chrA", 1_300_000), ("tiny2", 3_000)):
            seq = "".join(rnd.choice("ACGT") for _ in range(size))
            fh.write(f">{name}\n")
            fh.writelines(seq[i:i + 60] + "\n" for i in range(0, size, 60))
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    return fa


def _mem_available_mb():
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) // 1024
    except OSError:
        pass
    return None


def _needs_mb(mem_mb):
    avail = _mem_available_mb()
    if avail is not None and avail < mem_mb:
        pytest.skip(f"{avail} MB free, the case assumes {mem_mb} MB")


TASKSET = shutil.which("taskset")
CPU_SET = (sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity")
           else list(range(os.cpu_count() or 1)))
CPUS = len(CPU_SET)


def _run(tmp_path, fa, threads, mem_mb, cpus=None, hits=False):
    """Run the shell as Snakemake would (OMP_NUM_THREADS = threads), on the
    first `cpus` of the CPUs this test may use when given; with `hits`, the
    stub finds one structural RNA per chunk."""
    _needs_mb(mem_mb)
    out = tmp_path / f"out_{threads}_{mem_mb}_{cpus}"
    out.mkdir()
    stub_dir = tmp_path / "bin"
    stub_dir.mkdir(exist_ok=True)
    stub = stub_dir / "cmscan"
    stub.write_text(STUB)
    stub.chmod(0o755)
    record = out / "record.tsv"
    ns = SimpleNamespace
    cmd = _shell().format(
        CMSCAN_SLOTS_AWK=SLOTS,
        threads=threads,
        resources=ns(mem_mb=mem_mb),
        input=ns(fasta=fa, fai=f"{fa}.fai", rfam_cm="Rfam.cm", rfam_clanin="Rfam.clanin"),
        output=ns(structural_fa=out / "structural_rnas.fa", tblout=out / "infernal.tblout"),
        params=ns(threshold="ga", bin_size_bp=1_000_000),
        wildcards=ns(ref_genome="G"),
        log=out / "log.txt",
    )
    env = dict(os.environ, PATH=f"{stub_dir}:{os.environ['PATH']}", CMSCAN_RECORD=str(record),
               TMPDIR=str(tmp_path), OMP_NUM_THREADS=str(threads))
    if hits:
        env["CMSCAN_HITS"] = "1"
    prefix = [TASKSET, "-c", ",".join(map(str, CPU_SET[:cpus]))] if cpus else []
    res = subprocess.run(prefix + ["bash", "-c", "set -euo pipefail\n" + cmd],
                         capture_output=True, text=True, env=env)
    assert res.returncode == 0, res.stdout + res.stderr
    if hits:
        return out
    # The stub finds nothing: the job writes an empty FASTA, it doesn't fail
    # on the hit count (grep -c exits 1 on no match), and says so.
    assert (out / "structural_rnas.fa").read_text() == ""
    log = (out / "log.txt").read_text()
    assert "Found 0 structural RNA loci" in log
    assert "WARNING: no structural RNA found for G" in log
    rows = [line.split("\t") for line in record.read_text().splitlines()]
    return rows, (out / "log.txt").read_text()


def test_largest_first_and_every_chunk(tmp_path):
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=1, mem_mb=4000)
    assert [r[0] for r in rows] == ["chrA.fa", "chrB.fa", ".chrX.fa", "bin_0.fa"], log
    assert "Split genome into 4 chunks" in log


confined = pytest.mark.skipif(TASKSET is None or CPUS < 4, reason="needs taskset and 4 CPUs")
unconfined = pytest.mark.skipif(CPUS < 3, reason="needs more CPUs than the job's 2 threads")


@confined
def test_all_threads_when_confined_and_memory_allows(tmp_path):
    """Confined to its 4 cores, every cmscan gets the job's 4 threads."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=4, mem_mb=8000, cpus=4)
    assert {r[1] for r in rows} == {"4"}, log
    assert {r[2] for r in rows} == {"4"}, log
    assert "Running up to 4 cmscan jobs at once, 4 threads each" in log


@confined
def test_fewer_threads_when_memory_is_short(tmp_path):
    """4 GB: 85% shared by 4 cmscan leaves 850 MB each, room for one thread."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=4, mem_mb=4000, cpus=4)
    assert {r[1] for r in rows} == {"1"}, log


@confined
def test_fewer_at_once_when_memory_is_very_short(tmp_path):
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=4, mem_mb=2000, cpus=4)
    assert "Running up to 2 cmscan jobs at once, 1 threads each" in log
    assert len(rows) == 4


@unconfined
def test_threads_add_up_to_the_job_when_it_sees_more_cpus(tmp_path):
    """Seeing every CPU of the machine with 2 threads booked (OMP_NUM_THREADS
    set as Snakemake does), the 2 cmscan at once (the model's pick) get 1
    thread each."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=2, mem_mb=8000)
    assert {r[1] for r in rows} == {"1"}, log
    assert f"({CPUS} CPUs visible)" in log


@pytest.mark.skipif(CPUS < 8, reason="needs more CPUs than the job's 7 threads")
def test_unconfined_count_comes_from_the_model(tmp_path):
    """7 threads, chunks of 1.3, 1.1 and 1.0 Mb and a small bin: the model
    runs 3 at once rather than 4, so the three chromosomes get 3, 2 and 2
    threads (the largest taking the remainder) and the bin 2, never more than
    7 at once."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=7, mem_mb=8000)
    assert {r[0]: r[1] for r in rows} == {"chrA.fa": "3", "chrB.fa": "2", ".chrX.fa": "2", "bin_0.fa": "2"}, log
    assert "Running up to 3 cmscan jobs at once, 2-3 threads each" in log


@pytest.mark.skipif(CPUS < 8, reason="needs more CPUs than the job's 7 threads")
def test_unconfined_threads_follow_the_count_the_model_picks(tmp_path):
    """4 GB: with 4 cmscan at once each could take 1 thread, but the model
    runs 3, which memory allows 3 threads each, so the chromosomes get 3, 2
    and 2 (the largest taking the remainder), not 1."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=7, mem_mb=4000)
    assert {r[0]: r[1] for r in rows} == {"chrA.fa": "3", "chrB.fa": "2", ".chrX.fa": "2", "bin_0.fa": "2"}, log
    assert "Running up to 3 cmscan jobs at once, 2-3 threads each" in log


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools not on PATH")
def test_every_chunks_hits_are_merged(tmp_path):
    """The dot-named chunk's hit too: the merge lists tblouts with find, as a
    glob skipped it."""
    fa = _genome(tmp_path)
    out = _run(tmp_path, fa, threads=1, mem_mb=4000, hits=True)
    names = sorted(line.split("::")[1].split(":")[0]
                   for line in (out / "structural_rnas.fa").read_text().splitlines()
                   if line.startswith(">"))
    assert names == [".chrX", "chrA", "chrB", "tiny1"], names
    assert "Found 4 structural RNA loci" in (out / "log.txt").read_text()


def _slots(sizes, T, mem=27200, max_=None):
    big = max(sizes, default=0) // 10**6 + 1
    res = subprocess.run(
        ["awk", "-v", f"T={T}", "-v", f"max={max_ or min(T, len(sizes))}", "-v", f"mem={mem}",
         "-v", f"big={big}", "-f", str(SLOTS)],
        input="".join(f"{s}\n" for s in sizes), capture_output=True, text=True, check=True)
    return int(res.stdout)


MAIZE = [308, 244, 235, 247, 224, 174, 182, 181, 163, 152]


def test_model_gives_large_chromosomes_threads():
    """Maize-like: 10 chromosomes and 30 bins of scaffolds. One cmscan per
    thread would give each chromosome 1 thread; the model runs 5."""
    sizes = sorted((s * 10**6 for s in MAIZE), reverse=True) + [10**6] * 30
    assert _slots(sizes, 16) == 5


def test_model_runs_one_per_thread_on_many_equal_chunks():
    assert _slots([10**6] * 500, 16) == 16


def test_model_stays_within_max_and_handles_one_chunk():
    assert _slots([5 * 10**6], 16) == 1
    assert _slots([10**6] * 500, 16, max_=4) == 4
    assert _slots([], 16, max_=0) == 1


def test_model_counts_the_memory_cap():
    """With 4 GB to share, 5 cmscan at once could take 1 thread each beside a
    308 Mb chunk, so 16 threads are better spent on more at once (10) than
    with 27 GB (5)."""
    sizes = sorted((s * 10**6 for s in MAIZE), reverse=True) + [10**6] * 30
    assert _slots(sizes, 16) == 5
    assert _slots(sizes, 16, mem=4000) == 10
