"""The UpSet plots' "Distance to closest gene" violins.

The axis: distances are |distance| + 1 bp. When every region overlaps a gene
(every distance 1, as for the whole-chromosome sRNA clusters of a small
library), a log axis over a single value spread around 1 and the SI labels
printed 0.95 as "950 mbp". upset_distance_scale starts at 1 bp, reaches at
least 10 bp and has no break below 1 bp.

The counts: bedtools closest reports one row per tied gene, so a region
overlapping several genes was counted once per gene after the merge. Both
UpSet scripts (peaks and RAMPAGE TSS; sRNA clusters) keep one annotation row
per region before they merge.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"


def _rscript_with_ggplot2():
    rs = shutil.which("Rscript")
    if rs and subprocess.run([rs, "-e", "suppressMessages(library(ggplot2)); library(scales)"],
                             capture_output=True).returncode == 0:
        return rs
    return None


RSCRIPT = _rscript_with_ggplot2()
needs_r = pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with ggplot2 and scales")


def _run_r(code, tmp_path):
    f = tmp_path / "check.R"
    f.write_text(code)
    proc = subprocess.run([RSCRIPT, str(f), str(SCRIPTS)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return proc.stdout


@needs_r
def test_distance_axis(tmp_path):
    out = _run_r(r"""
suppressMessages({library(ggplot2)})
source(file.path(commandArgs(trailingOnly = TRUE)[1], "upset_common.R"))
axis <- function(d) {
  p <- ggplot(data.frame(x = "a", Distance = d), aes(x, Distance)) +
    geom_violin(scale = "width") + upset_distance_scale()
  pp <- ggplot_build(p)$layout$panel_params[[1]]$y
  cat(paste(pp$get_labels(), collapse = "|"), "\n")
  cat(10^min(pp$get_breaks(), na.rm = TRUE), "\n")
}
axis(rep(1, 5))
axis(c(1, 30, 2000, 150000))
""", tmp_path)
    flat, wide = out.strip().splitlines()[0::2], out.strip().splitlines()[1::2]
    assert "mbp" not in out
    assert flat[0].split("|")[0] == "1 bp" and "10 bp" in flat[0]
    assert float(wide[0]) >= 1 and float(wide[1]) >= 1
    assert "100 kbp" in flat[1]


def test_annotations_are_one_row_per_region():
    for script, region in (("R_Upset_plot_regions.R", "RegionID"),
                           ("R_Upset_plot_clusters.R", "ClusterID")):
        text = (SCRIPTS / script).read_text()
        read = re.search(r"annotated<-read\.delim\(args\[2\].*?\n(.*?)\n", text)
        assert read and "distinct(RegionID, .keep_all = TRUE)" in read.group(1), script
        assert f'merge(annotated, by="{region}")' in text, script
