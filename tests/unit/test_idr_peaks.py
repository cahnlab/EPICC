"""select_idr_peaks (ChIPseq.smk): idr_peaks__<sample>.<type>Peak holds the last
replicate's peaks that overlap a region reproducible in every pair."""

import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

CHIP = (Path(__file__).resolve().parents[2] / "workflow" / "rules" / "ChIPseq.smk").read_text()


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools not on PATH")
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
