"""config_validation.plot_ranges_spec / range_for (epicc output --heatmap|profile|browser-plot-range)."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))

from config_validation import plot_ranges_spec, range_for  # noqa: E402


EMPTY = {"heatmap": {}, "profile": {}, "browser": {}}


def test_empty():
    assert plot_ranges_spec({}) == EMPTY and plot_ranges_spec({"plot_ranges": None}) == EMPTY


def test_values():
    got = plot_ranges_spec({"plot_ranges": {"heatmap": {"ATAC": [0, 1]},
                                            "profile": {"RNAseq": [-5, 50.5]}}})
    assert got == {"heatmap": {"ATAC": (0.0, 1.0)}, "profile": {"RNAseq": (-5.0, 50.5)},
                   "browser": {}}


@pytest.mark.parametrize("bad", [[1], [1, "x"], [2, 1], [1, 1], "0:1", [True, 2],
                                 [0, float("inf")], [float("nan"), 1]])
def test_bad(bad):
    with pytest.raises(ValueError, match="plot_ranges.heatmap.ATAC"):
        plot_ranges_spec({"plot_ranges": {"heatmap": {"ATAC": bad}}})


@pytest.mark.parametrize("bad", [[0, 1], {"plot": {"ATAC": [0, 1]}}, {"heatmap": [0, 1]}])
def test_bad_shape(bad):
    with pytest.raises(ValueError, match="plot_ranges"):
        plot_ranges_spec({"plot_ranges": bad})


@pytest.mark.parametrize("dtype,mark,want", [
    ("ChIP", "H3K9me2", (0, 3)),       # mark wins
    ("ChIP", "H3K4me3", (0, 1)),       # type
    ("mCHG", "mCHG", (0, 50)),         # family mC
    ("RAMPAGE", "RAMPAGE", None),      # RNA doesn't reach RAMPAGE
    ("RNAseq", "RNAseq", (0, 9)),      # type and mark alike
    ("ATAC", "ATAC", None),
])
def test_range_for(dtype, mark, want):
    ranges = {"H3K9me2": (0, 3), "ChIP": (0, 1), "mC": (0, 50), "RNAseq": (0, 9)}
    assert range_for(ranges, dtype, mark) == want


def test_unmatched_keys_are_reported():
    from config_validation import unmatched_plot_ranges
    ranges = plot_ranges_spec({"plot_ranges": {
        "heatmap": {"atac": [0, 1], "ChIP": [0, 2], "H3K9me2": [0, 3]},
        "profile": {"mC": [0, 100], "sRNA_24nt": [0, 5], "default": [0, 1]}}})
    assert unmatched_plot_ranges(ranges, {"H3K9me2", "sRNA_24nt"}) == [
        "plot_ranges.heatmap.atac", "plot_ranges.profile.default"]
    assert unmatched_plot_ranges(plot_ranges_spec({}), set()) == []
