"""The UGE/SGE profile: a job is really sent with its qsub command, here to a
stand-in qsub that notes its arguments and runs the job script."""

import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
PROFILE = REPO / "profiles" / "uge"

QSUB = """#!/bin/bash
printf '%s\\n' "$*" >> "$QSUB_NOTES"
while [ $# -gt 1 ]; do
    if [ "$1" = "-o" ]; then log="$2"; fi
    shift
done
# Grid Engine puts a job whose log can't be opened in error
bash "$1" > "$log" 2>&1 || exit 1
echo "Your job 1 has been submitted"
"""

SNAKEFILE = """
rule all:
    input: "a.txt"
rule make_a:
    output: "a.txt"
    threads: 3
    resources: mem_mb = 32000
    shell: "echo hi > {output}"
"""


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not on PATH")
def test_a_job_is_sent_and_runs(tmp_path, monkeypatch):
    qsub = tmp_path / "bin" / "qsub"
    qsub.parent.mkdir()
    qsub.write_text(QSUB)
    qsub.chmod(0o755)
    work = tmp_path / "work"
    work.mkdir()
    (work / "Snakefile").write_text(SNAKEFILE)
    monkeypatch.setenv("QSUB_NOTES", str(tmp_path / "notes"))
    monkeypatch.setenv("PATH", str(qsub.parent), prepend=":")
    proc = subprocess.run(["snakemake", "--profile", str(PROFILE)], cwd=work,
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert (work / "a.txt").read_text() == "hi\n"
    (sent,) = (tmp_path / "notes").read_text().splitlines()
    assert "-pe threads 3 " in sent
    # counted once per slot: 3 x 10667 MB for the job's 32000
    assert "-l m_mem_free=10667M " in sent
    log = re.search(r"-o (hpclogs/make_a/smk_\d+\.log) -e \1 ", sent)
    assert log and (work / log.group(1)).is_file()


def test_it_marks_the_lines_to_adapt():
    """epicc init-profile sends the user to them."""
    text = (PROFILE / "config.yaml").read_text()
    assert len(re.findall(r"^#.*EDIT: \"", text, re.M)) == 2
