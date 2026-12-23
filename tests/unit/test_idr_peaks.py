"""The rules that keep the reproducible peaks (ChIPseq.smk).
idr_analysis_replicates: idr_peaks__<sample>.bed holds the regions reproducible
in every pair of replicates. select_idr_peaks: idr_peaks__<sample>.<type>Peak
holds the last replicate's peaks that overlap one. best_peaks_pseudoreps:
selected_peaks__<sample>.bedPeak holds the peaks both pseudo-replicates have."""

import os
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

CHIP = (Path(__file__).resolve().parents[2] / "workflow" / "rules" / "ChIPseq.smk").read_text()
needs_bedtools = pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools not on PATH")

# Writes the peaks of a pair ($IDR_PEAKS/<rep>_vs_<rep>), or stops the way
# $IDR_STOP says: "fail", or "kill" the job, as a scheduler does.
IDR = """#!/usr/bin/env bash
[[ "$1" == --version ]] && exit 0
while [[ "$1" != -o ]]; do shift; done
[[ "$IDR_STOP" == fail ]] && exit 1
[[ "$IDR_STOP" == kill ]] && { kill -9 $PPID; sleep 5; }
pair=${2#*__S__}
cp "$IDR_PEAKS/${pair%_peaks.*}" "$2"
"""


@needs_bedtools
def test_regions_reproducible_in_every_pair(tmp_path):
    """The same regions after a try that was killed half way, and none when idr
    fails for a pair."""
    rule = CHIP[CHIP.index("rule idr_analysis_replicates:"):CHIP.index("rule select_idr_peaks:")]
    shell = re.search(r'shell:\s+"""(.*?)"""', rule, re.S).group(1).replace("\\t", "\t").replace("\\n", "\n")
    out, genomes, pairs, tools, scratch = (tmp_path / n for n in ("out", "genomes", "pairs", "bin", "tmp"))
    for d in (out / "ChIP" / "peaks", out / "ChIP" / "reports", out / "ChIP" / "chkpts", genomes / "G",
              pairs, tools, scratch):
        d.mkdir(parents=True)
    (genomes / "G" / "chrom.sizes").write_text("Chr1\t10000\nChr2\t5000\n")
    (tools / "idr").write_text(IDR)
    (tools / "idr").chmod(0o755)
    for rep in "abc":
        (out / "ChIP" / "peaks" / f"peaks_se__final__{rep}_peaks.narrowPeak").write_text("")
    # score 540 and above is an IDR of 0.05 or less
    regions = {"a_vs_b": [("Chr1", 0, 300, 900), ("Chr1", 800, 900, 540), ("Chr2", 100, 200, 1000)],
               "a_vs_c": [("Chr1", 100, 400, 900), ("Chr1", 800, 900, 539), ("Chr2", 100, 200, 1000)],
               "b_vs_c": [("Chr1", 0, 400, 900), ("Chr1", 800, 900, 900), ("Chr2", 150, 250, 1000)]}
    for pair, rows in regions.items():
        (pairs / pair).write_text("".join(f"{c}\t{s}\t{e}\t.\t{score}\n" for c, s, e, score in rows))
    merged = out / "ChIP" / "peaks" / "idr_peaks__S.bed"
    cmd = shell.format(
        params=SimpleNamespace(sname="S", env="ChIP", paired="SE", peaktype="narrow", ref_genome="G",
                               replicate_pairs="a:b a:c b:c",
                               sid_prefixes="a=peaks_se b=peaks_se c=peaks_se"),
        output=SimpleNamespace(merged=merged, touch=out / "ChIP" / "chkpts" / "idr__S.done"),
        log=tmp_path / "idr.log", config={"output_dir": out, "genome_dir": genomes})

    def job(stop=""):
        env = {**os.environ, "PATH": f"{tools}:{os.environ['PATH']}", "TMPDIR": str(scratch),
               "IDR_PEAKS": str(pairs), "IDR_STOP": stop}
        return subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], env=env, capture_output=True, text=True)

    assert job("kill").returncode != 0 and not merged.exists()
    proc = job()
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert merged.read_text() == "Chr1\t100\t300\nChr2\t150\t200\n"
    assert sorted(p.name for p in merged.parent.glob("*") if "_vs_" not in p.name) == [
        "idr_peaks__S.bed", *(f"peaks_se__final__{rep}_peaks.narrowPeak" for rep in "abc")]
    assert job("fail").returncode == 0
    assert merged.read_text() == ""


@needs_bedtools
@pytest.mark.parametrize("regions, kept", [
    ("Chr1\t100\t200\nChr1\t900\t950\n", ["a", "c"]), ("", [])])
def test_peaks_in_reproducible_regions(tmp_path, regions, kept):
    rule = CHIP[CHIP.index("rule select_idr_peaks:"):CHIP.index("rule merging_bam_replicates:")]
    shell = re.search(r"shell:\s+'(.*)'", rule).group(1)
    peaks, reg, out = (tmp_path / n for n in ("rep2.narrowPeak", "idr.bed", "out.narrowPeak"))
    rows = [("a", 150, 260), ("b", 300, 400), ("c", 910, 920), ("d", 950, 990)]
    peaks.write_text("".join(f"Chr1\t{s}\t{e}\t{n}\t50\t.\t5.1\t9.2\t7.3\t40\n" for n, s, e in rows))
    reg.write_text(regions)
    cmd = shell.format(input=SimpleNamespace(peaks=peaks, regions=reg), output=out)
    subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], check=True)
    lines = out.read_text().splitlines()
    assert [ln.split("\t")[3] for ln in lines] == kept
    assert all(len(ln.split("\t")) == 10 for ln in lines), "the caller's columns are kept"


@needs_bedtools
def test_selected_peaks_are_in_both_halves(tmp_path):
    rule = CHIP[CHIP.index("rule best_peaks_pseudoreps:"):CHIP.index("rule make_peak_stats:")]
    shell = re.search(r'shell:\s+"""(.*?)"""', rule, re.S).group(1).replace("\\t", "\t").replace("\\n", "\n")
    out = tmp_path / "out"
    (out / "ChIP" / "peaks").mkdir(parents=True)
    (out / "empty.txt").write_text("")
    (tmp_path / "chrom.sizes").write_text("Chr1\t10000\n")
    peaks = {"merged": [("both", 100, 300), ("first", 1000, 1200), ("second", 2000, 2200), ("none", 3000, 3200)],
             "pseudo1": [("a", 120, 280), ("b", 1000, 1200)], "pseudo2": [("a", 90, 200), ("b", 2000, 2200)]}
    for name, rows in peaks.items():
        (tmp_path / name).write_text("".join(f"Chr1\t{s}\t{e}\t{n}\t50\t.\t5\t9\t8\t40\n" for n, s, e in rows))
    best, stats = out / "best.bed", out / "stats.txt"
    cmd = shell.format(
        input=SimpleNamespace(chrom_sizes=tmp_path / "chrom.sizes",
                              peakfiles=[*(tmp_path / n for n in peaks), out / "empty.txt"]),
        params=SimpleNamespace(sname="S", env="ChIP", peaktype="narrow"), log=tmp_path / "log",
        output=SimpleNamespace(bestpeaks=best, stats_pseudoreps=stats), config={"output_dir": out})
    proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + cmd], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert [line.split("\t")[3] for line in best.read_text().splitlines()] == ["both"]
    assert stats.read_text() == "Merged=4\nPseudos=1\nIDR=0\nSelected=1\n"
