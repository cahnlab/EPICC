"""build_structural_rna_db's thread split, run as the rule's own shell text.

cmscan is replaced by a stub that writes an empty tblout and records the chunk
it was given, its --cpu and the CPUs it may run on; samtools is the real one.
The shell must scan every chunk (a dot-named one too), start the largest
first, give each cmscan as many threads as the memory allows up to the job's,
and pin them to the job's thread count when the job sees more CPUs; a genome
with no hit gets an empty FASTA.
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


def _run(tmp_path, fa, threads, mem_mb):
    out = tmp_path / f"out_{threads}_{mem_mb}"
    out.mkdir()
    stub_dir = tmp_path / "bin"
    stub_dir.mkdir(exist_ok=True)
    stub = stub_dir / "cmscan"
    stub.write_text(STUB)
    stub.chmod(0o755)
    record = out / "record.tsv"
    ns = SimpleNamespace
    cmd = _shell().format(
        threads=threads,
        resources=ns(mem_mb=mem_mb),
        input=ns(fasta=fa, fai=f"{fa}.fai", rfam_cm="Rfam.cm", rfam_clanin="Rfam.clanin"),
        output=ns(structural_fa=out / "structural_rnas.fa", tblout=out / "infernal.tblout"),
        params=ns(threshold="ga", bin_size_bp=1_000_000),
        wildcards=ns(ref_genome="G"),
        log=out / "log.txt",
    )
    env = dict(os.environ, PATH=f"{stub_dir}:{os.environ['PATH']}", CMSCAN_RECORD=str(record),
               TMPDIR=str(tmp_path))
    res = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True,
                         text=True, env=env)
    assert res.returncode == 0, res.stdout + res.stderr
    # The stub finds nothing: the job writes an empty FASTA, it doesn't fail
    # on the hit count (grep -c exits 1 on no match).
    assert (out / "structural_rnas.fa").read_text() == ""
    assert "Found 0 structural RNA loci" in (out / "log.txt").read_text()
    rows =[line.split("\t") for line in record.read_text().splitlines()]
    return rows, (out / "log.txt").read_text()


def test_largest_first_and_every_chunk(tmp_path):
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=1, mem_mb=32000)
    assert [r[0] for r in rows] == ["chrA.fa", "chrB.fa", ".chrX.fa", "bin_0.fa"], log
    assert "Split genome into 4 chunks" in log


def test_all_threads_when_memory_allows(tmp_path):
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=4, mem_mb=32000)
    assert {r[1] for r in rows} == {"4"}, log
    assert "Running up to 4 cmscan jobs at once, 4 threads each" in log


def test_fewer_threads_when_memory_is_short(tmp_path):
    """4 GB: 85% shared by 4 cmscan leaves 850 MB each, room for one thread."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=4, mem_mb=4000)
    assert {r[1] for r in rows} == {"1"}, log


def test_fewer_at_once_when_memory_is_very_short(tmp_path):
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=4, mem_mb=2000)
    assert "Running up to 2 cmscan jobs at once, 1 threads each" in log
    assert len(rows) == 4


@pytest.mark.skipif(shutil.which("taskset") is None or (os.cpu_count() or 1) < 3,
                    reason="needs taskset and at least 3 CPUs")
def test_pinned_to_the_job_threads(tmp_path):
    """The job sees more CPUs than its 2 threads: every cmscan runs on 2."""
    fa = _genome(tmp_path)
    rows, log = _run(tmp_path, fa, threads=2, mem_mb=32000)
    assert {r[2] for r in rows} == {"2"}, log
    assert "on CPUs" in log
