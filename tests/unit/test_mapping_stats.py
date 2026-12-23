"""The mapping statistics of a ChIP or ATAC replicate (make_mapping_stats_pe,
make_mapping_stats_se): one row from the aligner's report, bowtie2's or
chromap's, and, unless the FASTQs came trimmed, the reads fastp counted before
trimming."""

import ast
import json
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
RULES = (REPO / "workflow" / "rules" / "ChIPseq.smk").read_text()

BOWTIE2 = {
    "PE": """900 reads; of these:
  900 (100.00%) were paired; of these:
    100 (11.11%) aligned concordantly 0 times
    600 (66.67%) aligned concordantly exactly 1 time
    200 (22.22%) aligned concordantly >1 times
    ----
    100 pairs aligned concordantly 0 times; of these:
      100 (100.00%) aligned discordantly 1 time
90.00% overall alignment rate
""",
    "SE": """900 reads; of these:
  900 (100.00%) were unpaired; of these:
    100 (11.11%) aligned 0 times
    600 (66.67%) aligned exactly 1 time
    200 (22.22%) aligned >1 times
88.89% overall alignment rate
"""}
# chromap counts reads, two per pair
CHROMAP = """Start to map reads.
Number of threads: 2
Loaded all sequences successfully in 0.00s, number of sequences: 1, number of bases: 200000.
Mapped {n} reads in 0.02s.
Mapped all reads in 0.02s.
Number of reads: {n}.
Number of mapped reads: {mapped}.
Number of uniquely mapped reads: {unique}.
Number of reads have multi-mappings: {multi}.
Number of candidates: {n}.
Number of mappings: {mapped}.
"""


def shell_of(rule):
    body = RULES[RULES.index(f"rule {rule}:"):]
    start = body.index('shell:\n        """') + len("shell:\n        ")
    return ast.literal_eval(body[start:body.index('"""', start + 3) + 3])


@pytest.mark.parametrize("trimmed", [False, True])
@pytest.mark.parametrize("aligner", ["bowtie2", "chromap"])
@pytest.mark.parametrize("layout", ["PE", "SE"])
def test_one_row_per_replicate(tmp_path, layout, aligner, trimmed):
    mates = 2 if layout == "PE" else 1
    report = tmp_path / "align.txt"
    report.write_text(BOWTIE2[layout] if aligner == "bowtie2" else CHROMAP.format(
        n=900 * mates, mapped=800 * mates, unique=600 * mates, multi=200 * mates))
    trim = tmp_path / "trim.json"
    trim.write_text(json.dumps({"summary": {"before_filtering": {"total_reads": 1000 * mates}}}))
    (tmp_path / "align.log").write_text("a line of uid1\n")
    out = tmp_path / "stats.txt"
    text = shell_of(f"make_mapping_stats_{layout.lower()}").format(
        input=SimpleNamespace(metrics_trim=trim, metrics_map=report, logs=tmp_path / "align.log"),
        output=SimpleNamespace(stat_file=out, log=tmp_path / "all.log"),
        params=SimpleNamespace(group="WT", levels="WT", sample_type="H3K9me2", replicate="rep1", ref_genome="G",
                               trimmed_fastq=trimmed, log_names="uid1=Sample"),
        NAME_REPORT=REPO / "workflow" / "scripts" / "name_report.py")
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + text], capture_output=True, text=True, cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    header, row = [line.split("\t") for line in out.read_text().splitlines()]
    row = dict(zip(header, row))
    # FASTQs given trimmed: every read passed
    assert row["Total_reads"] == ("900" if trimmed else "1000")
    assert [int(re.match(r"\d+", row[c]).group(0)) for c in
            ("Passing_filtering", "All_mapped_reads", "Uniquely_mapped_reads")] == [900, 800, 600]
    assert row["Passing_filtering"].endswith("(100%)" if trimmed else "(90%)")
    assert (tmp_path / "all.log").read_text() == "a line of Sample\n"
