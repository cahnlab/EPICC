"""Unit tests for workflow/scripts/sample_sheet.py"""

import pytest
import pandas as pd
from collections import OrderedDict
import sys
import os

# Add the workflow/scripts directory to the path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))
# samplefile_validation imports `from scripts.sample_sheet import ...`, which
# only resolves with the parent of the workflow/ tree on sys.path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow"))

from scripts.samplefile_validation import check_table  # noqa: E402

from sample_sheet import (
    VALID_ASSAYS,
    ASSAY_TO_ENV,
    ASSAY_TO_PEAKTYPE,
    parse_levels,
    levels_to_label,
    levels_to_factors,
    parse_read_files,
    get_seq_id_and_path,
    read_source,
    build_analysis_key,
    build_analysis_name,
    build_control_merge_key,
    build_control_group_name,
    control_group_name,
    build_analysis_to_replicates,
    get_replicate_sample_ids,
    identify_control_samples,
    get_control_sample_id,
    rampage_control_bams,
    get_analysis_samples,
    get_sample_field,
    add_derived_columns,
    read_sample_sheet,
    combine_assay_peaktype,
    PEAK_TYPE_ASSAYS,
)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def pombe_df():
    """A minimal pombe-like sample sheet, its Assay already folded with Peak_type."""
    data = {
        "Sample_ID": [
            "WT_H3K9me2_rep1", "WT_H3K9me2_rep2",
            "WT_WCE_rep1",
            "dcr1_H3K9me2_rep1",
            "WT_RNA_rep1", "WT_RNA_rep2",
            "dcr1_RNA_rep1",
            "WT_sRNA_rep1",
        ],
        "Assay": [
            "ChIP_broad", "ChIP_broad",
            "ChIP_broad",
            "ChIP_broad",
            "RNAseq", "RNAseq",
            "RNAseq",
            "sRNA",
        ],
        "Genome": ["Spombe"] * 8,
        "Levels": [
            "genotype:WT", "genotype:WT",
            "genotype:WT",
            "genotype:dcr1",
            "genotype:WT", "genotype:WT",
            "genotype:dcr1",
            "genotype:WT",
        ],
        "Replicate_ID": [
            "rep1", "rep2", "rep1", "rep1",
            "rep1", "rep2", "rep1", "rep1",
        ],
        "Read_files": [
            "SRR20678305", "SRR20678333",
            "SRR5445712",
            "SRR20678308",
            "SRR30889044", "SRR30889043",
            "SRR30889039",
            "SRR20678362",
        ],
        "Read_layout": [
            "PE", "PE", "PE", "PE",
            "SE", "SE", "SE", "SE",
        ],
        "IP_target": [
            "H3K9me2", "H3K9me2", "WCE",
            "H3K9me2",
            "", "", "", "",
        ],
        "Control": [
            "WT_WCE_rep1", "WT_WCE_rep1", "",
            "WT_WCE_rep1",
            "", "", "", "",
        ],
    }
    return pd.DataFrame(data)


# ---------------------------------------------------------------------------
# parse_levels
# ---------------------------------------------------------------------------

class TestParseLevels:
    def test_basic(self):
        result = parse_levels("genotype:WT,tissue:root")
        assert result == OrderedDict([("genotype", "WT"), ("tissue", "root")])

    def test_single_factor(self):
        result = parse_levels("genotype:WT")
        assert result == OrderedDict([("genotype", "WT")])

    def test_three_factors(self):
        result = parse_levels("genotype:WT,tissue:root,time:T0")
        assert len(result) == 3
        assert result["time"] == "T0"

    def test_whitespace_tolerant(self):
        result = parse_levels("genotype: WT , tissue: root")
        assert result == OrderedDict([("genotype", "WT"), ("tissue", "root")])

    def test_invalid_no_colon(self):
        with pytest.raises(ValueError, match="expected 'factor:level'"):
            parse_levels("genotype_WT")


class TestLevelsToLabel:
    def test_basic(self):
        assert levels_to_label("genotype:WT,tissue:root") == "WT_root"

    def test_single(self):
        assert levels_to_label("genotype:WT") == "WT"

    def test_three(self):
        assert levels_to_label("genotype:WT,tissue:root,time:T0") == "WT_root_T0"


class TestLevelsToFactors:
    def test_basic(self):
        assert levels_to_factors("genotype:WT,tissue:root") == ["genotype", "tissue"]


# ---------------------------------------------------------------------------
# parse_read_files
# ---------------------------------------------------------------------------

class TestParseReadFiles:
    def test_single_sra(self):
        parts, is_sra = parse_read_files("SRR20678305", "PE")
        assert parts == ["SRR20678305"]
        assert is_sra is True

    def test_merged_sra(self):
        parts, is_sra = parse_read_files("SRR111+SRR222+SRR333", "SE")
        assert parts == ["SRR111", "SRR222", "SRR333"]
        assert is_sra is True

    def test_ddbj_accession(self):
        parts, is_sra = parse_read_files("DRR400324", "PE")
        assert parts == ["DRR400324"]
        assert is_sra is True

    def test_ena_accession(self):
        parts, is_sra = parse_read_files("ERR123456", "SE")
        assert parts == ["ERR123456"]
        assert is_sra is True

    def test_local_se(self):
        parts, is_sra = parse_read_files("/path/to/reads.fq.gz", "SE")
        assert parts == ["/path/to/reads.fq.gz"]
        assert is_sra is False

    def test_local_pe(self):
        parts, is_sra = parse_read_files("/path/r1.fq.gz,/path/r2.fq.gz", "PE")
        assert parts == ["/path/r1.fq.gz,/path/r2.fq.gz"]
        assert is_sra is False


class TestGetSeqIdAndPath:
    def test_sra(self):
        seq_id, fq_path = get_seq_id_and_path("SRR20678305", "PE")
        assert seq_id == "SRR20678305"
        assert fq_path == "SRA"

    def test_sra_merged(self):
        seq_id, fq_path = get_seq_id_and_path("SRR111+SRR222", "SE")
        assert seq_id == "SRR111,SRR222"
        assert fq_path == "SRA"

    def test_ddbj(self):
        seq_id, fq_path = get_seq_id_and_path("DRR400324", "PE")
        assert seq_id == "DRR400324"
        assert fq_path == "SRA"

    def test_bam(self):
        seq_id, fq_path = get_seq_id_and_path("/path/to/sample.bam", "SE")
        assert seq_id == "sample"
        assert fq_path == "/path/to/sample.bam"

    def test_bam_url(self):
        url = "https://labshare.cshl.edu/shares/martienssen/www-data/eernst-ashimada-20250919/as5-1-wt_Rep1.bam"
        seq_id, fq_path = get_seq_id_and_path(url, "SE")
        assert seq_id == "as5-1-wt_Rep1"
        assert fq_path == url

    def test_bedmethyl_url(self):
        url = "https://example.com/data/sample.bed.gz"
        seq_id, fq_path = get_seq_id_and_path(url, "SE")
        assert seq_id == "sample"
        assert fq_path == url

    def test_bedmethyl_url_with_query_params(self):
        url = "https://example.com/data/sample.bed.gz?token=abc123"
        seq_id, fq_path = get_seq_id_and_path(url, "SE")
        assert seq_id == "sample"
        assert fq_path == url

    def test_fastq_url_se(self):
        url = "https://example.com/reads.fastq.gz"
        seq_id, fq_path = get_seq_id_and_path(url, "SE")
        assert seq_id == "URL"
        assert fq_path == url

    def test_fastq_url_pe(self):
        r1 = "https://example.com/r1.fq.gz"
        r2 = "https://example.com/r2.fq.gz"
        seq_id, fq_path = get_seq_id_and_path(f"{r1},{r2}", "PE")
        assert seq_id == "URL"
        assert fq_path == f"{r1},{r2}"


# ---------------------------------------------------------------------------
# Analysis key / name
# ---------------------------------------------------------------------------

class TestBuildAnalysisKey:
    def test_chip(self, pombe_df):
        row = pombe_df.iloc[0]
        key = build_analysis_key(row)
        assert key == ("ChIP_broad", "WT", "H3K9me2", "Spombe")

    def test_rnaseq(self, pombe_df):
        row = pombe_df.iloc[5]
        key = build_analysis_key(row)
        assert key == ("RNAseq", "WT", "", "Spombe")


class TestBuildAnalysisName:
    def test_chip(self, pombe_df):
        row = pombe_df.iloc[0]
        name = build_analysis_name(row)
        assert name == "ChIP_broad__WT__H3K9me2__Spombe"

    def test_rnaseq(self, pombe_df):
        row = pombe_df.iloc[5]
        name = build_analysis_name(row)
        assert name == "RNAseq__WT__Spombe"


# ---------------------------------------------------------------------------
# Analysis-to-replicates
# ---------------------------------------------------------------------------

class TestBuildAnalysisToReplicates:
    def test_basic(self, pombe_df):
        a2r = build_analysis_to_replicates(pombe_df)
        # WT H3K9me2 ChIP has 2 reps
        key = ("ChIP_broad", "WT", "H3K9me2", "Spombe")
        assert key in a2r
        assert a2r[key] == ["rep1", "rep2"]

    def test_controls_excluded(self, pombe_df):
        a2r = build_analysis_to_replicates(pombe_df)
        # Input samples should not appear as analysis keys
        for key in a2r:
            assert key[2] != "WCE"  # IP_target should never be a control type

    def test_single_rep(self, pombe_df):
        a2r = build_analysis_to_replicates(pombe_df)
        key = ("ChIP_broad", "dcr1", "H3K9me2", "Spombe")
        assert key in a2r
        assert a2r[key] == ["rep1"]


# ---------------------------------------------------------------------------
# Control handling
# ---------------------------------------------------------------------------

class TestIdentifyControlSamples:
    def test_basic(self, pombe_df):
        controls = identify_control_samples(pombe_df)
        assert controls == {"WT_WCE_rep1"}


class TestGetControlSampleId:
    def test_has_control(self, pombe_df):
        ctrl = get_control_sample_id("WT_H3K9me2_rep1", pombe_df)
        assert ctrl == "WT_WCE_rep1"

    def test_no_control(self, pombe_df):
        ctrl = get_control_sample_id("WT_RNA_rep1", pombe_df)
        assert ctrl is None

    def test_is_control(self, pombe_df):
        ctrl = get_control_sample_id("WT_WCE_rep1", pombe_df)
        assert ctrl is None


class TestControlMergeAcrossAssay:
    """Control rows that represent the same biological material (Input/WCE/IgG)
    merge into one replicate group even if individual rep rows are labeled
    with different peak types (one ChIP_broad, one ChIP_narrow), but not
    across assays: a CUT&RUN and a CUT&Tag IgG are different experiments.
    See build_control_merge_key. The merged control is named after its group
    (build_control_group_name), never after one of its replicates.
    """

    @pytest.fixture
    def mixed_assay_df(self):
        # rep1 Input labeled ChIP_broad, rep2 Input labeled ChIP_narrow —
        # biologically the same Input pool. Two IPs (one of each Assay) each
        # point at one of the Input reps via the Control column.
        return pd.DataFrame({
            "Sample_ID": [
                "WT_leaf_H3K9me2_rep1", "WT_leaf_H3K4me3_rep1",
                "WT_leaf_Input_rep1", "WT_leaf_Input_rep2",
            ],
            "Assay": [
                "ChIP_broad", "ChIP_narrow",
                "ChIP_broad", "ChIP_narrow",
            ],
            "Genome": ["ColCEN"] * 4,
            "Levels": ["genotype:WT,tissue:leaf"] * 4,
            "Replicate_ID": ["rep1", "rep1", "rep1", "rep2"],
            "Read_files": ["SRR1", "SRR2", "SRR3", "SRR4"],
            "Read_layout": ["PE"] * 4,
            "IP_target": ["H3K9me2", "H3K4me3", "Input", "Input"],
            "Control": [
                "WT_leaf_Input_rep1", "WT_leaf_Input_rep2",
                "", "",
            ],
        })

    def test_merge_key_drops_peak_type(self, mixed_assay_df):
        rep1_key = build_control_merge_key(mixed_assay_df.iloc[2])
        rep2_key = build_control_merge_key(mixed_assay_df.iloc[3])
        assert rep1_key == rep2_key == ("ChIP", "WT_leaf", "Input", "ColCEN")

    def test_merge_key_differs_from_full_analysis_key(self, mixed_assay_df):
        # build_analysis_key still distinguishes the peak type — only the
        # control-merge variant strips it.
        rep1_full = build_analysis_key(mixed_assay_df.iloc[2])
        rep2_full = build_analysis_key(mixed_assay_df.iloc[3])
        assert rep1_full != rep2_full

    def test_group_name_names_no_replicate(self, mixed_assay_df):
        for i in (2, 3):
            assert build_control_group_name(mixed_assay_df.iloc[i]) == \
                "ChIP__WT_leaf__Input__ColCEN"

    def test_either_replicate_names_the_same_group(self, mixed_assay_df):
        for ctrl in ("WT_leaf_Input_rep1", "WT_leaf_Input_rep2"):
            assert control_group_name(ctrl, mixed_assay_df) == \
                "ChIP__WT_leaf__Input__ColCEN"

    def test_group_holds_both_replicates(self, mixed_assay_df):
        reps = get_replicate_sample_ids("ChIP__WT_leaf__Input__ColCEN", mixed_assay_df)
        assert set(reps) == {"WT_leaf_Input_rep1", "WT_leaf_Input_rep2"}

    def test_a_replicate_name_is_no_group(self, mixed_assay_df):
        # The merged control is reached by its group name only.
        assert get_replicate_sample_ids("WT_leaf_Input_rep1", mixed_assay_df) == []

    def test_not_a_control_has_no_group(self, mixed_assay_df):
        assert control_group_name("WT_leaf_H3K9me2_rep1", mixed_assay_df) is None

    def _with(self, df, rows):
        return pd.concat([df, pd.DataFrame(rows)], ignore_index=True)

    def test_different_ip_target_does_not_merge(self, mixed_assay_df):
        # A separate IgG control with the same Levels/Genome but different
        # IP_target must NOT merge with the Input group.
        df = self._with(mixed_assay_df, {
            "Sample_ID": ["WT_leaf_IgG_rep1", "WT_leaf_TF_rep1"],
            "Assay": ["ChIP_broad", "ChIP_narrow"],
            "Genome": ["ColCEN"] * 2, "Levels": ["genotype:WT,tissue:leaf"] * 2,
            "Replicate_ID": ["rep1"] * 2, "Read_files": ["SRR5", "SRR6"],
            "Read_layout": ["PE"] * 2, "IP_target": ["IgG", "TF1"],
            "Control": ["", "WT_leaf_IgG_rep1"],
        })
        assert control_group_name("WT_leaf_IgG_rep1", df) == "ChIP__WT_leaf__IgG__ColCEN"
        assert get_replicate_sample_ids("ChIP__WT_leaf__IgG__ColCEN", df) == ["WT_leaf_IgG_rep1"]
        assert "WT_leaf_IgG_rep1" not in get_replicate_sample_ids(
            "ChIP__WT_leaf__Input__ColCEN", df)

    def test_cut_run_and_cut_tag_controls_do_not_merge(self):
        # Same Levels, IP_target and Genome, both rep1: two experiments.
        df = pd.DataFrame({
            "Sample_ID": ["WT_CR_H3K27me3_rep1", "WT_CR_IgG_rep1",
                          "WT_CT_H3K27me3_rep1", "WT_CT_IgG_rep1"],
            "Assay": ["CUT_RUN_broad", "CUT_RUN", "CUT_TAG_broad", "CUT_TAG"],
            "Genome": ["G"] * 4, "Levels": ["genotype:WT"] * 4,
            "Replicate_ID": ["rep1"] * 4, "Read_files": ["a", "b", "c", "d"],
            "Read_layout": ["PE"] * 4,
            "IP_target": ["H3K27me3", "IgG", "H3K27me3", "IgG"],
            "Control": ["WT_CR_IgG_rep1", "", "WT_CT_IgG_rep1", ""],
        })
        assert control_group_name("WT_CR_IgG_rep1", df) == "CUT_RUN__WT__IgG__G"
        assert control_group_name("WT_CT_IgG_rep1", df) == "CUT_TAG__WT__IgG__G"
        assert get_replicate_sample_ids("CUT_RUN__WT__IgG__G", df) == ["WT_CR_IgG_rep1"]
        assert get_replicate_sample_ids("CUT_TAG__WT__IgG__G", df) == ["WT_CT_IgG_rep1"]

    def test_unnamed_control_replicate_is_not_merged(self, mixed_assay_df):
        # One IP row names one control: a control replicate no row names is
        # not part of the merged control.
        df = self._with(mixed_assay_df, {
            "Sample_ID": ["WT_leaf_Input_rep3"], "Assay": ["ChIP"],
            "Genome": ["ColCEN"], "Levels": ["genotype:WT,tissue:leaf"],
            "Replicate_ID": ["rep3"], "Read_files": ["SRR7"],
            "Read_layout": ["PE"], "IP_target": ["Input"], "Control": [""],
        })
        assert set(get_replicate_sample_ids("ChIP__WT_leaf__Input__ColCEN", df)) == \
            {"WT_leaf_Input_rep1", "WT_leaf_Input_rep2"}


# ---------------------------------------------------------------------------
# Analysis samples (non-control)
# ---------------------------------------------------------------------------

class TestGetAnalysisSamples:
    def test_controls_excluded(self, pombe_df):
        analysis = get_analysis_samples(pombe_df)
        # Controls should not appear
        assert "WT_WCE_rep1" not in analysis["Sample_ID"].values

    def test_deduplicated(self, pombe_df):
        analysis = get_analysis_samples(pombe_df)
        # WT H3K9me2 has 2 reps but should appear once in analysis
        chip_wt = analysis[
            (analysis["Assay"] == "ChIP_broad") &
            (analysis["IP_target"] == "H3K9me2") &
            (analysis["Levels"].str.contains("WT"))
        ]
        assert len(chip_wt) == 1


# ---------------------------------------------------------------------------
# Field lookup
# ---------------------------------------------------------------------------

class TestGetSampleField:
    def test_basic(self, pombe_df):
        val = get_sample_field("WT_H3K9me2_rep1", pombe_df, "Assay")
        assert val == "ChIP_broad"

    def test_missing(self, pombe_df):
        val = get_sample_field("nonexistent", pombe_df, "Assay")
        assert val is None


class TestCombinedAssayTokensRejectedOnInput:
    """The combined token is internal only: a sheet gives Assay and Peak_type,
    and add_derived_columns folds them into the token that output paths and
    env / peak-type lookups are built from."""

    HEADER = ("Assay\tGenome\tLevels\tReplicate_ID\tRead_files\t"
              "Read_layout\tIP_target\tControl\tPeak_type")

    def _sheet(self, tmp_path, assay, peak_type):
        f = tmp_path / "s.tsv"
        f.write_text("\n".join([
            self.HEADER,
            f"{assay}\tG\tgenotype:WT\trep1\tSRR1\tSE\tInput\t\t{peak_type}",
            f"{assay}\tG\tgenotype:WT\trep1\tSRR2\tSE\tH3K9me2\tWT_ChIP_Input_rep1\t{peak_type}",
        ]) + "\n")
        return read_sample_sheet(f)

    @pytest.mark.parametrize("assay", [
        "ChIP_broad", "ChIP_narrow", "CUT_RUN_broad", "CUT_TAG_narrow",
    ])
    def test_combined_assay_is_a_validation_error(self, tmp_path, assay):
        df = self._sheet(tmp_path, assay, "")
        with pytest.raises(ValueError, match=f"Assay must be one of .*, got '{assay}'"):
            check_table(df, check_paths=False)

    def test_separated_form_passes(self, tmp_path):
        df = self._sheet(tmp_path, "ChIP", "broad")
        check_table(df, check_paths=False)  # no raise

    def test_combine_still_produces_the_internal_token(self, tmp_path):
        """Rejecting it as input must not stop add_derived_columns making it."""
        df = add_derived_columns(self._sheet(tmp_path, "ChIP", "broad"))
        assert set(df["Assay"]) == {"ChIP_broad"}
        assert set(df["env"]) == {"ChIP"}


class TestCUTAssayVocabulary:
    """Sample_sheet should treat CUT&RUN/CUT&Tag as IP_PEAK_ASSAYS routed to the ChIP env."""

    def test_both_in_valid_assays(self):
        for a in ("CUT_RUN", "CUT_TAG"):
            assert a in VALID_ASSAYS

    def test_combined_tokens_are_not_accepted_input(self):
        """The combined form is internal only; a sheet must use Assay+Peak_type."""
        for a in ("ChIP_broad", "ChIP_narrow",
                  "CUT_RUN_broad", "CUT_RUN_narrow",
                  "CUT_TAG_broad", "CUT_TAG_narrow"):
            assert a not in VALID_ASSAYS

    def test_all_four_route_to_chip_env(self):
        for a in ("CUT_RUN_broad", "CUT_RUN_narrow",
                  "CUT_TAG_broad", "CUT_TAG_narrow"):
            assert ASSAY_TO_ENV[a] == "ChIP"

    def test_peaktype_suffix_matches_designation(self):
        for a in ("CUT_RUN_broad", "CUT_TAG_broad"):
            assert ASSAY_TO_PEAKTYPE[a] == "broad"
        for a in ("CUT_RUN_narrow", "CUT_TAG_narrow"):
            assert ASSAY_TO_PEAKTYPE[a] == "narrow"

    def test_in_ip_peak_assays_set(self):
        from workflow.scripts.sample_sheet import IP_PEAK_ASSAYS
        for a in ("ChIP_broad", "ChIP_narrow",
                  "CUT_RUN_broad", "CUT_RUN_narrow",
                  "CUT_TAG_broad", "CUT_TAG_narrow"):
            assert a in IP_PEAK_ASSAYS
        # Non-IP assays must not leak into the set
        for a in ("ATAC", "RNAseq", "RAMPAGE", "sRNA", "WGBS", "dmC"):
            assert a not in IP_PEAK_ASSAYS


# ---------------------------------------------------------------------------
# Derived columns
# ---------------------------------------------------------------------------

class TestAddDerivedColumns:
    @pytest.fixture
    def pombe_sheet(self, pombe_df):
        """pombe_df as read_sample_sheet gives it: Assay and Peak_type apart."""
        assay = pombe_df["Assay"].str.partition("_")
        return pombe_df.assign(Assay=assay[0], Peak_type=assay[2])

    def test_basic_columns_exist(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        for col in ["data_type", "ref_genome", "replicate", "paired",
                     "line", "sample_type", "levels_label", "env",
                     "sample_name", "mapped_name"]:
            assert col in result.columns, f"Missing column: {col}"

    def test_sample_name_is_sample_id(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        assert (result["sample_name"] == result["Sample_ID"]).all()

    def test_env_mapping(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        chip_rows = result[result["Assay"] == "ChIP_broad"]
        assert (chip_rows["env"] == "ChIP").all()

    def test_line_from_levels(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        wt_row = result[result["Sample_ID"] == "WT_H3K9me2_rep1"].iloc[0]
        assert wt_row["line"] == "WT"

    def test_sample_type_chip(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        wt_chip = result[result["Sample_ID"] == "WT_H3K9me2_rep1"].iloc[0]
        assert wt_chip["sample_type"] == "H3K9me2"

    def test_sample_type_rna(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        rna_row = result[result["Sample_ID"] == "WT_RNA_rep1"].iloc[0]
        assert rna_row["sample_type"] == "RNAseq"

    def test_read_source(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        row = result[result["Sample_ID"] == "WT_H3K9me2_rep1"].iloc[0]
        assert read_source(row) == ("SRR20678305", "SRA")

    def test_source_present(self, tmp_path):
        from sample_sheet import source_present
        a, b = tmp_path / "a.fq.gz", tmp_path / "b.fq.gz"
        a.write_text("x")
        assert source_present("SRA")
        assert source_present(f"{a}")
        assert not source_present(f"{a},{b}")
        b.write_text("x")
        assert source_present(f"{a},{b}+{a}")
        assert source_present(f"https://host/r.fq.gz+{a}")
        assert not source_present(str(tmp_path / "gone.bam"))

    def test_levels_label(self, pombe_sheet):
        result = add_derived_columns(pombe_sheet)
        row = result[result["Sample_ID"] == "WT_H3K9me2_rep1"].iloc[0]
        assert row["levels_label"] == "WT"


class TestReadSampleSheet:
    HEADER = "Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl\tPeak_type"
    ROW_A = "ChIP\tColCEN\tgenotype:WT\trep1\tSRR000001\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad"
    ROW_B = "ChIP\tColCEN\tgenotype:WT\trep2\tSRR000002\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad"
    ROW_C = "ChIP\tColCEN\tgenotype:WT\trep1\tSRR000003\tSE\tInput\t\t"

    def test_full_line_comments_skipped(self, tmp_path):
        f = tmp_path / "samples.tsv"
        f.write_text(
            "\n".join([
                "# this is a header comment",
                self.HEADER,
                "# parked sample, do not run",
                self.ROW_A,
                self.ROW_C,
            ]) + "\n"
        )
        df = read_sample_sheet(f)
        assert sorted(df["Sample_ID"]) == ["WT_ChIP_H3K9me2_rep1", "WT_ChIP_Input_rep1"]

    def test_no_comments_unaffected(self, tmp_path):
        f = tmp_path / "samples.tsv"
        f.write_text("\n".join([self.HEADER, self.ROW_A, self.ROW_B, self.ROW_C]) + "\n")
        df = read_sample_sheet(f)
        assert sorted(df["Sample_ID"]) == [
            "WT_ChIP_H3K9me2_rep1", "WT_ChIP_H3K9me2_rep2", "WT_ChIP_Input_rep1"]


class TestPeakTypeSeparation:
    """Assay and Peak_type are separate columns, folded into one internal token."""

    HEADER = ("Assay\tPeak_type\tGenome\tLevels\tReplicate_ID\t"
              "Read_files\tRead_layout\tIP_target\tControl")

    def _read(self, tmp_path, rows):
        f = tmp_path / "s.tsv"
        f.write_text("\n".join([self.HEADER] + rows) + "\n")
        return read_sample_sheet(f)

    def test_combine_helper(self):
        assert combine_assay_peaktype("ChIP", "broad") == "ChIP_broad"
        assert combine_assay_peaktype("CUT_TAG", "narrow") == "CUT_TAG_narrow"
        # a combined token is left as it is
        assert combine_assay_peaktype("ChIP_broad", "") == "ChIP_broad"
        # non-peak / ATAC / missing peak type: unchanged
        assert combine_assay_peaktype("ATAC", "") == "ATAC"
        assert combine_assay_peaktype("RNAseq", "") == "RNAseq"
        assert combine_assay_peaktype("ChIP", "") == "ChIP"

    def test_peak_type_assays_collapsed(self):
        assert PEAK_TYPE_ASSAYS == {"ChIP", "CUT_RUN", "CUT_TAG"}

    def test_separated_form_combines_and_keeps_peak_in_name(self, tmp_path):
        df = self._read(tmp_path, [
            "ChIP\tbroad\tG\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_ChIP_Input_rep1",
            "ChIP\tbroad\tG\tgenotype:WT\trep1\tSRR2\tSE\tInput\t",
        ])
        c = add_derived_columns(df)
        assert list(c["Assay"]) == ["ChIP_broad", "ChIP_broad"]
        assert set(c["env"]) == {"ChIP"}
        ip = c[c["Sample_ID"] == "WT_ChIP_H3K9me2_rep1"].iloc[0]
        assert build_analysis_name(ip) == "ChIP_broad__WT__H3K9me2__G"


class TestRampageControls:
    """The RNA-seq BAMs a RAMPAGE sample's TSS are called against."""

    @pytest.fixture
    def sheet(self, tmp_path):
        def make(*rampage, genomes="G"):
            rows = ["Assay\tGenome\tLevels\tReplicate_ID\tRead_files\tRead_layout\tIP_target\tControl"]
            srr = 0
            for assay, levels, rep, control in (
                    *(("RNAseq", t, r, "") for t in ("leaf", "root") for r in ("rep1", "rep2")),
                    ("RNAseq", "ear", "rep1", ""), *(("RAMPAGE", *r) for r in rampage)):
                srr += 1
                genome = "G" if assay == "RNAseq" else genomes
                rows.append(f"{assay}\t{genome}\ttissue:{levels}\t{rep}\tSRR{srr}\tPE\t\t{control}")
            path = tmp_path / "samples.tsv"
            path.write_text("\n".join(rows) + "\n")
            return add_derived_columns(read_sample_sheet(str(path)))
        return make

    @pytest.mark.parametrize("name", ["leaf_RAMPAGE_rep1__G", "leaf_RAMPAGE_rep2__G", "RAMPAGE__leaf__G"])
    def test_without_a_control_the_rnaseq_of_its_levels(self, sheet, name):
        df = sheet(("leaf", "rep1", ""), ("leaf", "rep2", ""))
        assert rampage_control_bams(name, df) == ["merged__RNAseq__leaf__G"]

    def test_the_named_controls_whatever_their_levels(self, sheet):
        df = sheet(("leaf", "rep1", "root_RNA_rep1"), ("leaf", "rep2", "root_RNA_rep2"))
        assert rampage_control_bams("leaf_RAMPAGE_rep1__G", df) == ["final__root_RNA_rep1__G"]
        assert rampage_control_bams("RAMPAGE__leaf__G", df) == ["merged__RNAseq__root__G"]

    def test_one_control_or_those_of_two_samples(self, sheet):
        df = sheet(("leaf", "rep1", "root_RNA_rep1"), ("leaf", "rep2", "root_RNA_rep1"))
        assert rampage_control_bams("RAMPAGE__leaf__G", df) == ["final__root_RNA_rep1__G"]
        df = sheet(("leaf", "rep1", "root_RNA_rep1"), ("leaf", "rep2", "ear_RNA_rep1"))
        assert rampage_control_bams("RAMPAGE__leaf__G", df) == ["final__root_RNA_rep1__G", "final__ear_RNA_rep1__G"]

    def test_none(self, sheet):
        df = sheet(("stem", "rep1", ""), ("ear", "rep1", ""))
        assert rampage_control_bams("RAMPAGE__stem__G", df) == []
        assert rampage_control_bams("RAMPAGE__ear__G", df) == ["final__ear_RNA_rep1__G"]

    def test_a_control_without_a_row_for_the_genome(self, sheet):
        df = sheet(("leaf", "rep1", "root_RNA_rep1"), genomes="G,H")
        assert rampage_control_bams("leaf_RAMPAGE_rep1__G", df) == ["final__root_RNA_rep1__G"]
        with pytest.raises(ValueError, match="root_RNA_rep1__H, has no RNA-seq row"):
            rampage_control_bams("leaf_RAMPAGE_rep1__H", df)
