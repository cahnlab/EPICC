"""`define_chipseq_target_file`: the input of a motif analysis, from its name.

`find_motifs_in_file` takes its regions from `define_chipseq_target_file`, which
reads the `{peak_file}` wildcard through `_motif_input`: a peak file the
pipeline makes (`selected_peaks__`, `idr_peaks__`, `peaks_{pe,se,atac}__`) or the
options file's `motif_target_file_label`. Any other name raises a ValueError
naming it (#155), rather than handing Snakemake a missing input.

A replicate's peak file is named after its mapped_name
(`peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks`, the target
`motifs_allreps` asks for), which `_motif_input` looked up among the bare
Sample_IDs: every per-replicate motif target was "unknown", and a run with
`motifs_allreps: true` stopped while building the DAG. A `peaks_` name is
now known only as the peak calls name it: the replicate's mapped_name or the
analysis name, with the prefix of its layout and env and a category it is
called as, a replicate only if its peaks can be called (not a control).
The options file's label is checked first, so a label named like a pipeline
peak file (`peaks_H3K4me3`, from `epicc output --input-file peaks_H3K4me3.bed`)
is still the label.

The functions are exec'd out of the rule files rather than reimplemented,
with the Snakefile's sample lookups, over the ChIP fixture sheet.
"""

import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
SNAKEFILE = REPO / "workflow" / "Snakefile"
CHIP_SMK = REPO / "workflow" / "rules" / "ChIPseq.smk"
SHEET = REPO / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
sys.path.insert(0, str(REPO / "workflow" / "scripts"))

from sample_sheet import (  # noqa: E402
    ASSAY_TO_PEAKTYPE,
    add_derived_columns,
    build_analysis_name,
    get_analysis_samples,
    match_sample_rows,
    peak_callable_rows,
    read_sample_sheet,
)

SNAKEFILE_FUNCS = ("get_sample_info_from_name",)
CHIP_FUNCS = ("get_peaktype_for_env", "_resolve_assay", "_peaktype_for_assay",
              "_motif_input", "define_chipseq_target_file", "define_jaspar_db")

LABEL = "my_targets"
CONFIG = {
    "motif_target_file_label": LABEL,
    "motif_target_file": "/data/target_regions.bed",
    "motif_ref_genome": "other_genome",
    "atac_callpeaks": {"peaktype": "narrow"},
}


def _source(path, name):
    m = re.search(rf"^def {re.escape(name)}\(.*?(?=^\S)", path.read_text(), re.S | re.M)
    assert m, f"{name} not found in {path.name}"
    return m.group(0)


@pytest.fixture(scope="module")
def ns():
    """The rule-file functions, bound to the ChIP fixture's sample tables."""
    samples = add_derived_columns(read_sample_sheet(str(SHEET)))
    analysis_samples = add_derived_columns(get_analysis_samples(samples))
    space = {
        "pd": pd,
        "config": CONFIG,
        "samples": samples,
        "analysis_samples": analysis_samples,
        "RESULTS_DIR": "results",
        "GENOMES_DIR": "genomes",
        "ASSAY_TO_PEAKTYPE": ASSAY_TO_PEAKTYPE,
        "match_sample_rows": match_sample_rows,
        "peak_callable_rows": peak_callable_rows,
        "jaspar_db_for": lambda genome: f"jaspar_of_{genome}",
    }
    for path, names in ((SNAKEFILE, SNAKEFILE_FUNCS), (CHIP_SMK, CHIP_FUNCS)):
        for name in names:
            exec(compile(_source(path, name), str(path), "exec"), space)
    # the Snakefile's own renaming: an analysis row's name is its analysis name
    m = re.search(r"^if not analysis_samples\.empty:\n.*?(?=^\S)", SNAKEFILE.read_text(),
                  re.S | re.M)
    assert m, "the analysis_samples renaming block not found in the Snakefile"
    space["build_analysis_name"] = build_analysis_name
    exec(compile(m.group(0), str(SNAKEFILE), "exec"), space)
    return space


def _wc(peak_file, env="ChIP"):
    return SimpleNamespace(env=env, peak_file=peak_file)


UNKNOWN = [
    "no_such_file",
    # pipeline prefixes, over names the sheet doesn't have
    "selected_peaks__ChIP_broad__WT__H3K27me3__test_genome",
    "idr_peaks__ChIP_narrow__ghost__H3K4me3__test_genome",
    "peaks_se__final__ghost_ChIP_H3K4me3_rep1__test_genome_peaks",
    # a known replicate on a genome it isn't mapped to
    "peaks_se__final__WT_ChIP_H3K4me3_rep1__other_genome_peaks",
    # a replicate by its bare Sample_ID: its peak calls carry the genome
    "peaks_se__final__WT_ChIP_H3K4me3_rep1_peaks",
    # the prefix of the other layout (the replicate is SE, the analysis PE)
    "peaks_pe__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks",
    "peaks_se__merged__ChIP_broad__WT__H3K9me2__test_genome_peaks",
    # a category the sample isn't called as
    "peaks_se__merged__WT_ChIP_H3K4me3_rep1__test_genome_peaks",
    "peaks_pe__final__ChIP_broad__WT__H3K9me2__test_genome_peaks",
    # controls: no rule calls their peaks
    "peaks_pe__final__WT_ChIP_WCE_rep1__test_genome_peaks",
    "peaks_se__final__WT_ChIP_Input_rep1__test_genome_peaks",
    # no _peaks suffix, or nothing after the prefix
    "peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome",
    "peaks_se",
    # the target label with something added
    f"{LABEL}_v2",
]


class TestUnknownName:
    @pytest.mark.parametrize("peak_file", UNKNOWN)
    def test_raises_naming_it(self, ns, peak_file):
        with pytest.raises(ValueError, match=re.escape(f"{peak_file} is unknown")) as e:
            ns["define_chipseq_target_file"](_wc(peak_file))
        assert "motif_target_file_label" in str(e.value)

    @pytest.mark.parametrize("peak_file", UNKNOWN)
    def test_motif_input_returns_none(self, ns, peak_file):
        assert ns["_motif_input"]("ChIP", peak_file) is None

    @pytest.mark.parametrize("peak_file", [
        "peaks_atac__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks",
        "peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks",
    ])
    def test_other_env(self, ns, peak_file):
        """A ChIP sample's peaks asked for under ATAC."""
        assert ns["_motif_input"]("ATAC", peak_file) is None

    def test_jaspar_db_raises_too(self, ns):
        """tomtom's database lookup goes through the same name resolution."""
        with pytest.raises(ValueError, match=re.escape("no_such_file is unknown")):
            ns["define_jaspar_db"](_wc("no_such_file"))


class TestKnownName:
    @pytest.mark.parametrize("peak_file, region_file", [
        ("selected_peaks__ChIP_broad__WT__H3K9me2__test_genome",
         "results/ChIP/peaks/selected_peaks__ChIP_broad__WT__H3K9me2__test_genome.bedPeak"),
        ("idr_peaks__ChIP_narrow__WT__H3K4me3__test_genome",
         "results/ChIP/peaks/idr_peaks__ChIP_narrow__WT__H3K4me3__test_genome.bed"),
        ("peaks_pe__merged__ChIP_broad__mutant__H3K9me2__test_genome_peaks",
         "results/ChIP/peaks/peaks_pe__merged__ChIP_broad__mutant__H3K9me2__test_genome_peaks.broadPeak"),
        # a replicate, by its mapped_name (motifs_allreps)
        ("peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks",
         "results/ChIP/peaks/peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks.narrowPeak"),
        ("peaks_pe__final__mutant_ChIP_H3K9me2_rep2__test_genome_peaks",
         "results/ChIP/peaks/peaks_pe__final__mutant_ChIP_H3K9me2_rep2__test_genome_peaks.broadPeak"),
        # pseudo-replicate calls: an analysis's, and a sole replicate's
        ("peaks_se__pseudo1__ChIP_narrow__WT__H3K4me3__test_genome_peaks",
         "results/ChIP/peaks/peaks_se__pseudo1__ChIP_narrow__WT__H3K4me3__test_genome_peaks.narrowPeak"),
        ("peaks_se__pseudo2__WT_ChIP_H3K4me3_rep1__test_genome_peaks",
         "results/ChIP/peaks/peaks_se__pseudo2__WT_ChIP_H3K4me3_rep1__test_genome_peaks.narrowPeak"),
    ])
    def test_pipeline_peak_file(self, ns, peak_file, region_file):
        assert ns["define_chipseq_target_file"](_wc(peak_file)) == [
            region_file, "genomes/test_genome/test_genome.fa"]

    @pytest.mark.parametrize("label", [
        "peaks_H3K4me3", "selected_peaks__mine", "idr_peaks__mine"])
    def test_label_like_a_peak_file(self, ns, monkeypatch, label):
        """epicc output names the label after the input file (peaks_H3K4me3.bed):
        it is the label, not an unknown pipeline peak file."""
        monkeypatch.setitem(ns["config"], "motif_target_file_label", label)
        assert ns["define_chipseq_target_file"](_wc(label)) == [
            "/data/target_regions.bed", "genomes/other_genome/other_genome.fa"]

    def test_target_label(self, ns):
        """The label's regions and genome come from the options file."""
        assert ns["define_chipseq_target_file"](_wc(LABEL)) == [
            "/data/target_regions.bed", "genomes/other_genome/other_genome.fa"]
        assert ns["define_jaspar_db"](_wc(LABEL)) == "jaspar_of_other_genome"
