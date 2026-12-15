"""Genome as a separate token: multi-genome sheets and mapped_name (issue #39).

Sample_ID identifies the library, not the alignment. Read processing stays
genome-free so one download+trim serves every reference; everything from
alignment onward carries the genome in `mapped_name`.
"""

import os
import sys

import pandas as pd
import pytest

_REPO_ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(_REPO_ROOT, "workflow", "scripts"))
sys.path.insert(0, os.path.join(_REPO_ROOT, "workflow"))

from sample_sheet import (  # noqa: E402
    add_derived_columns,
    analysis_control_group,
    control_group_name,
    explode_genomes,
    get_replicate_sample_ids,
    identify_control_samples,
    parse_genomes,
    read_sample_sheet,
)
from scripts.samplefile_validation import check_table  # noqa: E402

# No Sample_ID column: it is derived from Levels/Assay/IP_target/Replicate_ID.
HEADER = ("Assay\tGenome\tLevels\tReplicate_ID\tRead_files\t"
          "Read_layout\tIP_target\tControl")


def _sheet(tmp_path, rows, name="s.tsv"):
    f = tmp_path / name
    f.write_text("\n".join([HEADER] + rows) + "\n")
    return f


class TestParseGenomes:
    @pytest.mark.parametrize("raw,expected", [
        ("ColCEN", ["ColCEN"]),
        ("B73,W22", ["B73", "W22"]),
        (" B73 , W22 ", ["B73", "W22"]),
        ("B73,,W22", ["B73", "W22"]),
    ])
    def test_splits(self, raw, expected):
        assert parse_genomes(raw) == expected


class TestExplode:
    def test_one_row_per_genome(self):
        df = pd.DataFrame([{"Sample_ID": "s1", "Genome": "B73,W22"}])
        out = explode_genomes(df)
        assert list(out["Genome"]) == ["B73", "W22"]
        assert list(out["Sample_ID"]) == ["s1", "s1"]

    def test_single_genome_untouched(self):
        df = pd.DataFrame([{"Sample_ID": "s1", "Genome": "B73"}])
        assert list(explode_genomes(df)["Genome"]) == ["B73"]

    def test_repeated_reference_rejected(self):
        # After the explode a repeat is indistinguishable from two real rows,
        # so it has to be caught here.
        df = pd.DataFrame([{"Sample_ID": "s1", "Genome": "B73,B73"}])
        with pytest.raises(ValueError, match="more than once"):
            explode_genomes(df)


class TestMappedName:
    def test_mapped_name_is_sample_and_genome(self, tmp_path):
        f = _sheet(tmp_path, [
            "RNAseq\tB73,W22\tgenotype:WT\trep1\tSRR1\tSE\t\t",
        ])
        df = add_derived_columns(read_sample_sheet(f))
        assert sorted(df["mapped_name"]) == ["WT_RNA_rep1__B73", "WT_RNA_rep1__W22"]
        # sample_name stays bare: it is the pre-alignment identity.
        assert set(df["sample_name"]) == {"WT_RNA_rep1"}

    def test_single_genome_mapped_name(self, tmp_path):
        f = _sheet(tmp_path, [
            "RNAseq\tB73\tgenotype:WT\trep1\tSRR1\tSE\t\t",
        ])
        df = add_derived_columns(read_sample_sheet(f))
        assert list(df["mapped_name"]) == ["WT_RNA_rep1__B73"]


class TestValidation:
    def test_multi_genome_sheet_validates(self, tmp_path):
        # Same Sample_ID and same reads on both exploded rows is the whole point.
        f = _sheet(tmp_path, [
            "RNAseq\tB73,W22\tgenotype:WT\trep1\tSRR1\tSE\t\t",
        ])
        check_table(read_sample_sheet(f), check_paths=False)  # no raise

    def test_genome_with_double_underscore_rejected(self, tmp_path):
        # '__' is the delimiter in '{Sample_ID}__{Genome}'.
        f = _sheet(tmp_path, [
            "RNAseq\tB73__v5\tgenotype:WT\trep1\tSRR1\tSE\t\t",
        ])
        with pytest.raises(ValueError, match="must not contain '__'"):
            check_table(read_sample_sheet(f), check_paths=False)

    def test_genuine_duplicate_still_rejected(self, tmp_path):
        # Same Sample_ID AND same genome is still a real duplicate.
        f = _sheet(tmp_path, [
            "RNAseq\tB73\tgenotype:WT\trep1\tSRR1\tSE\t\t",
            "RNAseq\tB73\tgenotype:WT\trep1\tSRR2\tSE\t\t",
        ])
        with pytest.raises(ValueError, match="same Sample_ID as row #1"):
            check_table(read_sample_sheet(f), check_paths=False)

    def test_shared_reads_across_samples_still_rejected(self, tmp_path):
        # Two DIFFERENT samples pointing at one accession remains an error.
        f = _sheet(tmp_path, [
            "RNAseq\tB73\tgenotype:WT\trep1\tSRR1\tSE\t\t",
            "RNAseq\tB73\tgenotype:WT\trep2\tSRR1\tSE\t\t",
        ])
        with pytest.raises(ValueError, match="is also used by"):
            check_table(read_sample_sheet(f), check_paths=False)


class TestControlMergeAcceptsQualifiedNames:
    """A control's merge group is found from its mapped_name, not only a bare
    Sample_ID, and holds only that genome's replicates.

    An empty input list is legal in Snakemake, so a failed lookup only shows up
    as `samtools merge` with no inputs at runtime (#71) — dry-runs pass.
    """

    ROWS = [
        "ChIP\tB73,W22\tgenotype:WT\trep1\tSRR0000001\tSE\tH3K9me2\tWT_ChIP_Input_rep1",
        "ChIP\tB73,W22\tgenotype:WT\trep2\tSRR0000002\tSE\tH3K9me2\tWT_ChIP_Input_rep2",
        "ChIP\tB73,W22\tgenotype:WT\trep1\tSRR0000003\tSE\tInput\t",
        "ChIP\tB73,W22\tgenotype:WT\trep2\tSRR0000004\tSE\tInput\t",
    ]

    def _df(self, tmp_path):
        return add_derived_columns(read_sample_sheet(_sheet(tmp_path, self.ROWS)))

    def test_qualified_control_name_names_its_group(self, tmp_path):
        df = self._df(tmp_path)
        assert control_group_name("WT_ChIP_Input_rep1__B73", df) == "ChIP__WT__Input__B73"
        assert get_replicate_sample_ids("ChIP__WT__Input__B73", df) == [
            "WT_ChIP_Input_rep1__B73", "WT_ChIP_Input_rep2__B73"]

    def test_bare_control_name_still_resolves(self, tmp_path):
        df = self._df(tmp_path)
        assert control_group_name("WT_ChIP_Input_rep1", df) is not None

    def test_replicates_never_mix_genomes(self, tmp_path):
        df = self._df(tmp_path)
        for genome in ("B73", "W22"):
            group = control_group_name("WT_ChIP_Input_rep1__" + genome, df)
            assert group == f"ChIP__WT__Input__{genome}"
            got = get_replicate_sample_ids(group, df)
            assert got, f"no replicates for {group}"
            assert {g.rsplit("__", 1)[1] for g in got} == {genome}

    def test_either_replicate_names_the_same_group(self, tmp_path):
        df = self._df(tmp_path)
        assert (control_group_name("WT_ChIP_Input_rep1__B73", df)
                == control_group_name("WT_ChIP_Input_rep2__B73", df))

    def test_unknown_name_still_returns_empty(self, tmp_path):
        df = self._df(tmp_path)
        assert get_replicate_sample_ids("nope__B73", df) == []
        assert control_group_name("nope__B73", df) is None


class TestAnalysisControlGroup:
    """A merged sample's merged control: one merge group for all its
    replicates' controls, mapped to the sample's genome."""

    HEADER = HEADER + "\tPeak_type"

    def _df(self, tmp_path, rows):
        f = tmp_path / "ctrl.tsv"
        f.write_text("\n".join([self.HEADER] + rows) + "\n")
        return add_derived_columns(read_sample_sheet(f))

    def test_replicates_naming_one_group(self, tmp_path):
        df = self._df(tmp_path, [
            "ChIP\tB73\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR2\tSE\tH3K9me2\tWT_ChIP_Input_rep2\tbroad",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR3\tSE\tInput\t\t",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR4\tSE\tInput\t\t",
        ])
        assert analysis_control_group("ChIP_broad__WT__H3K9me2__B73", df) == "ChIP__WT__Input__B73"

    def test_controls_of_two_groups_are_pooled(self, tmp_path):
        df = self._df(tmp_path, [
            "ChIP\tB73\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR2\tSE\tH3K9me2\tWT_ChIP_WCE_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR3\tSE\tInput\t\t",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR4\tSE\tWCE\t\t",
        ])
        name = analysis_control_group("ChIP_broad__WT__H3K9me2__B73", df)
        assert name == "ChIP_broad__WT__H3K9me2__B73__controls"
        assert get_replicate_sample_ids(name, df) == [
            "WT_ChIP_Input_rep1__B73", "WT_ChIP_WCE_rep1__B73"]

    def test_a_control_only_another_sample_names_is_left_out(self, tmp_path):
        # Input rep2 is in the Input group only because H3K4me3 names it:
        # H3K9me2's merged control is Input rep1 alone, not the group.
        df = self._df(tmp_path, [
            "ChIP\tB73\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR2\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR5\tSE\tH3K4me3\tWT_ChIP_Input_rep2\tnarrow",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR3\tSE\tInput\t\t",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR4\tSE\tInput\t\t",
        ])
        assert get_replicate_sample_ids("ChIP__WT__Input__B73", df) == [
            "WT_ChIP_Input_rep1__B73", "WT_ChIP_Input_rep2__B73"]
        # one control replicate: its own final BAM, no merged copy
        assert analysis_control_group("ChIP_broad__WT__H3K9me2__B73", df) == \
            "WT_ChIP_Input_rep1__B73"

    def test_samples_naming_the_same_controls_share_one_merged_control(self, tmp_path):
        # H3K9me2 and H3K27me3 both name Input rep1 and rep2; H3K4me3 names
        # rep3. Their merged control is one file, named after the first.
        df = self._df(tmp_path, [
            "ChIP\tB73\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR2\tSE\tH3K9me2\tWT_ChIP_Input_rep2\tbroad",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR6\tSE\tH3K27me3\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR7\tSE\tH3K27me3\tWT_ChIP_Input_rep2\tbroad",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR5\tSE\tH3K4me3\tWT_ChIP_Input_rep3\tnarrow",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR3\tSE\tInput\t\t",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR4\tSE\tInput\t\t",
            "ChIP\tB73\tgenotype:WT\trep3\tSRR8\tSE\tInput\t\t",
        ])
        shared = "ChIP_broad__WT__H3K27me3__B73__controls"
        assert analysis_control_group("ChIP_broad__WT__H3K9me2__B73", df) == shared
        assert analysis_control_group("ChIP_broad__WT__H3K27me3__B73", df) == shared
        assert get_replicate_sample_ids(shared, df) == [
            "WT_ChIP_Input_rep1__B73", "WT_ChIP_Input_rep2__B73"]

    def test_a_control_that_is_no_pulldown_row_is_named_as_such(self, tmp_path):
        df = self._df(tmp_path, [
            "ChIP\tB73\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_RNA_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep2\tSRR2\tSE\tH3K9me2\tWT_RNA_rep1\tbroad",
            "RNAseq\tB73\tgenotype:WT\trep1\tSRR3\tSE\t\t\t",
        ])
        with pytest.raises(ValueError, match="is not a ChIP, CUT&RUN or CUT&Tag sample"):
            analysis_control_group("ChIP_broad__WT__H3K9me2__B73", df)

    @pytest.mark.parametrize("tissue", ["stomach", "colon"])
    def test_hg38_ctcf_pools_the_two_controls_its_donors_name(self, tissue):
        # D1 (PE) names the PE CTCFInput, D2 (SE) the SE Input; donor 1's SE
        # Input, which only H3K27ac names, stays out.
        path = os.path.join(_REPO_ROOT, "tests", "integration", "data",
                            "test_samples_hg38_chr21.tsv")
        df = add_derived_columns(read_sample_sheet(path))
        sample = f"ChIP_narrow__{tissue}__CTCF__hg38_chr21"
        name = analysis_control_group(sample, df)
        assert name == sample + "__controls"
        assert get_replicate_sample_ids(name, df) == [
            f"{tissue}_ChIP_CTCFInput_D1__hg38_chr21", f"{tissue}_ChIP_Input_D2__hg38_chr21"]
        # H3K27ac names both Inputs: the whole group, shared
        assert analysis_control_group(f"ChIP_broad__{tissue}__H3K27ac__hg38_chr21", df) == \
            f"ChIP__{tissue}__Input__hg38_chr21"

    def test_control_missing_for_a_genome_stops_the_run(self, tmp_path):
        df = self._df(tmp_path, [
            "ChIP\tB73,W22\tgenotype:WT\trep1\tSRR1\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73,W22\tgenotype:WT\trep2\tSRR2\tSE\tH3K9me2\tWT_ChIP_Input_rep1\tbroad",
            "ChIP\tB73\tgenotype:WT\trep1\tSRR3\tSE\tInput\t\t",
        ])
        assert analysis_control_group("ChIP_broad__WT__H3K9me2__B73", df) == "WT_ChIP_Input_rep1__B73"
        with pytest.raises(ValueError, match="has no row in the sample sheet for that genome"):
            analysis_control_group("ChIP_broad__WT__H3K9me2__W22", df)

    def test_rampage_rna_controls_are_no_merge_group(self, tmp_path):
        df = self._df(tmp_path, [
            "RAMPAGE\tB73\tgenotype:WT\trep1\tSRR1\tSE\t\tWT_RNA_rep1\t",
            "RNAseq\tB73\tgenotype:WT\trep1\tSRR2\tSE\t\t\t",
        ])
        assert control_group_name("WT_RNA_rep1__B73", df) is None


class TestEveryControlInEveryFixtureResolves:
    """No control may resolve to an empty replicate list, in any fixture."""

    SHEETS = [
        "test_samples_pombe.tsv",
        "test_samples_colcen.tsv",
        "test_samples_hg38_chr21.tsv",
    ]

    @pytest.mark.parametrize("sheet", SHEETS)
    def test_controls_resolve_to_their_replicates(self, sheet):
        path = os.path.join(_REPO_ROOT, "tests", "integration", "data", sheet)
        if not os.path.exists(path):
            pytest.skip(f"{sheet} not present")
        df = add_derived_columns(read_sample_sheet(path))
        controls = set(identify_control_samples(df))
        if not controls:
            pytest.skip(f"{sheet} declares no controls")
        checked = 0
        for _, row in df[df["Sample_ID"].isin(controls)].iterrows():
            name = row["mapped_name"]
            if row["env"] != "ChIP":
                # RAMPAGE names an RNA-seq row as Control: no merge group
                assert control_group_name(name, df) is None
                continue
            got = get_replicate_sample_ids(control_group_name(name, df), df)
            assert got, f"{sheet}: control {name} resolved to no replicates"
            assert name in got, f"{sheet}: {name} missing from its own group {got}"
            checked += 1
        assert checked > 0
