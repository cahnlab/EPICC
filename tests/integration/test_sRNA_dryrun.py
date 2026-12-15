"""
Integration tests for small RNA (sRNA) workflow using Snakemake dry-run.

These tests verify that the Snakemake DAG can be correctly built and wildcards
resolved for the sRNA assay type without actually executing the rules.

Test samples (from test_samples_sRNA.tsv):
  WT_sRNA_rep1        sRNA  SE  genotype:WT
  WT_sRNA_rep2        sRNA  SE  genotype:WT
  mutant_sRNA_rep1    sRNA  SE  genotype:mutant
  mutant_sRNA_rep2    sRNA  SE  genotype:mutant
  mutant2_sRNA_rep1   sRNA  SE  genotype:mutant2
"""

import os
import re
import pytest
from pathlib import Path

from tests.integration.conftest import (
    load_output_dir, run_snakemake_dryrun, run_snakemake_dag,
)


# Mark all tests in this module as integration tests
pytestmark = pytest.mark.integration

_OUTPUT_DIR = load_output_dir("test_options_sRNA.yaml")


# ---------------------------------------------------------------------------
# Target path constants
# ---------------------------------------------------------------------------

# Per-replicate targets are genome-qualified (mapped_name), as the pipeline
# builds them. A bare path is still constructible from the wildcards but is
# not what any generator requests.
_G = "test_genome"

# Per-replicate sized bigwig targets
WT_REP1_21NT_PLUS = f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__21nt__plus.bw"
WT_REP1_24NT_PLUS = f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__24nt__plus.bw"
WT_REP1_21NT_MINUS = f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__21nt__minus.bw"

# Size stats target
WT_REP1_SIZE_STATS = f"{_OUTPUT_DIR}/sRNA/reports/sizes_stats__WT_sRNA_rep1__{_G}.txt"

# Cluster BED file target
WT_REP1_CLUSTERS = f"{_OUTPUT_DIR}/sRNA/mapped/WT_sRNA_rep1__{_G}/clusters.bed"

# Analysis-level names (Assay__levels_label__Genome)
SRNA_WT_ANALYSIS = "sRNA__WT__test_genome"
SRNA_MUTANT_ANALYSIS = "sRNA__mutant__test_genome"

# Merged-replicate bigwig targets (analysis-level)
WT_MERGED_21NT_PLUS = f"{_OUTPUT_DIR}/sRNA/tracks/{SRNA_WT_ANALYSIS}__21nt__plus.bw"
MUTANT_MERGED_21NT_PLUS = f"{_OUTPUT_DIR}/sRNA/tracks/{SRNA_MUTANT_ANALYSIS}__21nt__plus.bw"


@pytest.fixture(scope="module")
def test_options(repo_root):
    """Get the path to the test options file."""
    config_path = repo_root / "tests" / "integration" / "data" / "test_options_sRNA.yaml"
    assert config_path.exists(), f"Test options file not found at {config_path}"
    return str(config_path)


# ===========================================================================
# TestBasic
# ===========================================================================

class TestBasic:
    """Basic sanity checks for the sRNA test configuration."""

    def test_snakemake_installed(self, snakemake_available):
        """Test that snakemake is available."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed or not in PATH")

    def test_options_file_exists(self, test_options):
        """Test that the test options file exists."""
        assert Path(test_options).exists()

    def test_sample_file_exists(self, repo_root):
        """Test that the test sample file exists."""
        sample_file = repo_root / "tests" / "integration" / "data" / "test_samples_sRNA.tsv"
        assert sample_file.exists()


# ===========================================================================
# TestSRNAWorkflow
# ===========================================================================

class TestSRNAWorkflow:
    """Test sRNA workflow dry-run."""

    def test_srna_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for sRNA sized bigwig target."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_srna_includes_map_srna(self, snakemake_available, repo_root, test_options):
        """Test that sRNA workflow includes map_srna rule."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "map_srna" in output, "sRNA workflow should use map_srna rule"

    def test_srna_includes_expected_rules(self, snakemake_available, repo_root, test_options):
        """Test that sRNA workflow includes key expected rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        expected_rules = [
            "map_srna",
            "track_srna",
            "link_track",
        ]
        for rule in expected_rules:
            assert rule in output, f"Expected sRNA rule '{rule}' not found in dry-run output"


# ===========================================================================
# TestStructuralRNADepletion
# ===========================================================================

class TestStructuralRNADepletion:
    """Test structural RNA depletion is in the DAG when enabled."""

    def test_deplete_structural_rnas_in_dag(self, snakemake_available, repo_root, test_options):
        """Test that deplete_structural_rnas rule is in the DAG."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "deplete_structural_rnas" in output, \
            "Structural RNA depletion should be in the DAG by default"

    def test_bt2_structural_index_in_dag(self, snakemake_available, repo_root, test_options):
        """Test that bowtie2 structural RNA index building is in the DAG."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "make_bt2_indices_for_structural_RNAs" in output, \
            "Structural RNA bt2 index should be in the DAG"


def _auto_structural_options(src, dest, extra=""):
    """Copy an options file without structural_rna_fafile (auto-derived path)."""
    lines = [l for l in Path(src).read_text().splitlines(keepends=True)
             if "structural_rna_fafile" not in l]
    dest.write_text("".join(lines) + extra)
    return str(dest)


class TestAutoStructuralRNAClasses:
    """Auto-derived structural RNAs go through the Rfam class selection."""

    def test_auto_path_selects_classes(self, snakemake_available, repo_root,
                                       test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = _auto_structural_options(
            test_options, tmp_path / "opts.yaml",
            "structural_rna_classes:\n  keep: [\"miRNA\"]\n")
        result = run_snakemake_dryrun(repo_root, opts, WT_REP1_21NT_PLUS,
                                      ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        for rule in ("build_structural_rna_db", "download_rfam_family_table",
                     "select_structural_rna_classes",
                     "make_bt2_indices_for_structural_RNAs"):
            assert rule in output, f"{rule} missing from the DAG"
        assert '--selection "filter:rRNA,snRNA,tRNA;keep:miRNA"' in output
        assert "structural_rnas_selected.fa" in output

    def test_rfam_release_pinned(self, snakemake_available, repo_root,
                                 test_options, tmp_path):
        """Rfam comes from its 15.1 folder into genomes/rfam/15.1/, never CURRENT."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = _auto_structural_options(test_options, tmp_path / "opts.yaml")
        result = run_snakemake_dryrun(repo_root, opts, WT_REP1_21NT_PLUS,
                                      ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "download_rfam" in output and "download_rfam_family_table" in output
        assert "/pub/databases/Rfam/15.1/Rfam.cm.gz" in output
        assert "/pub/databases/Rfam/15.1/database_files/family.txt.gz" in output
        assert "/CURRENT/" not in output
        assert "rfam/15.1/Rfam.cm" in output and "rfam/15.1/family.txt.gz" in output
        # what is built from the release is kept under it
        for f in ("infernal.tblout", "structural_rnas_selected.fa", "structural_rnas_bt2_index"):
            assert f"structural_RNAs/{_G}/rfam_15.1/{f}" in output, f

    def test_unpinned_own_fasta_queries_nothing(self, snakemake_available, repo_root,
                                                test_options, tmp_path):
        """A genome with its own structural RNA FASTA needs no Rfam: an
        unpinned run neither queries Rfam nor warns, and its index sits
        under fafile/."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = tmp_path / "opts.yaml"
        opts.write_text(Path(test_options).read_text() + "\nrfam_pin_release: false\n")
        result = run_snakemake_dryrun(repo_root, str(opts), WT_REP1_21NT_PLUS,
                                      ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "rfam_pin_release is false" not in output
        assert "Rfam release" not in output
        assert "download_rfam" not in output
        assert f"structural_RNAs/{_G}/fafile/structural_rnas_bt2_index" in output

    def test_refused_pin_value_stops_the_run(self, snakemake_available, repo_root,
                                             test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = tmp_path / "opts.yaml"
        opts.write_text(Path(test_options).read_text() + "\nrfam_pin_release: maybe\n")
        result = run_snakemake_dryrun(repo_root, str(opts), WT_REP1_21NT_PLUS)
        assert result.returncode != 0
        assert "rfam_pin_release must be true or false" in result.stdout + result.stderr

    def test_user_fasta_skips_selection(self, snakemake_available, repo_root,
                                        test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS)
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "select_structural_rna_classes" not in output
        assert "build_structural_rna_db" not in output

    def test_overlap_warns_and_keep_wins(self, snakemake_available, repo_root,
                                         test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = _auto_structural_options(
            test_options, tmp_path / "opts.yaml",
            "structural_rna_classes:\n  filter: [rRNA, tRNA]\n  keep: [tRNA]\n")
        result = run_snakemake_dryrun(repo_root, opts, WT_REP1_21NT_PLUS,
                                      ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "'keep' wins" in output
        assert '--selection "filter:rRNA;keep:tRNA"' in output

    def test_unknown_class_refused_at_startup(self, snakemake_available,
                                              repo_root, test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = _auto_structural_options(
            test_options, tmp_path / "opts.yaml",
            "structural_rna_classes:\n  keep: [microRNA]\n")
        result = run_snakemake_dryrun(repo_root, opts, WT_REP1_21NT_PLUS)
        assert result.returncode != 0
        assert "microRNA" in result.stdout + result.stderr


_DEPLETION_RULES = ("deplete_structural_rnas", "make_bt2_indices_for_structural_RNAs",
                    "build_structural_rna_db", "select_structural_rna_classes",
                    "download_rfam")


class TestNoDepletion:
    """filter: [] (or the deprecated structural_rna_depletion: false) skips
    the Rfam scan and the depletion step entirely."""

    def _assert_no_depletion(self, result):
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        for rule in _DEPLETION_RULES:
            assert rule not in output, f"{rule} should not run"
        assert "map_srna" in output
        return output

    @pytest.mark.parametrize("explicit_fasta", [False, True])
    def test_empty_filter_skips_depletion(self, snakemake_available, repo_root,
                                          test_options, tmp_path, explicit_fasta):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        extra = "structural_rna_classes:\n  filter: []\n"
        if explicit_fasta:
            opts = tmp_path / "opts.yaml"
            opts.write_text(Path(test_options).read_text() + extra)
            opts = str(opts)
        else:
            opts = _auto_structural_options(test_options, tmp_path / "opts.yaml", extra)
        self._assert_no_depletion(run_snakemake_dryrun(
            repo_root, opts, WT_REP1_21NT_PLUS, ["--printshellcmds"]))

    def test_deprecated_false_skips_depletion(self, snakemake_available,
                                              repo_root, test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = _auto_structural_options(test_options, tmp_path / "opts.yaml",
                                        "structural_rna_depletion: false\n")
        output = self._assert_no_depletion(run_snakemake_dryrun(
            repo_root, opts, WT_REP1_21NT_PLUS, ["--printshellcmds"]))
        assert "structural_rna_depletion: false is deprecated" in output

    def test_deprecated_true_still_depletes(self, snakemake_available,
                                            repo_root, test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        opts = tmp_path / "opts.yaml"
        opts.write_text(Path(test_options).read_text()
                        + "structural_rna_depletion: true\n")
        result = run_snakemake_dryrun(repo_root, str(opts), WT_REP1_21NT_PLUS,
                                      ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "deplete_structural_rnas" in output
        assert "structural_rna_depletion: true is deprecated" in output


# ===========================================================================
# TestSizeFiltering
# ===========================================================================

class TestSizeFiltering:
    """Test size-filtered bigwig generation."""

    def test_21nt_plus_bigwig_resolves(self, snakemake_available, repo_root, test_options):
        """Test that 21nt plus-strand bigwig target resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS)
        assert result.returncode == 0, f"Dry-run failed for 21nt plus: {result.stderr}"

    def test_24nt_plus_bigwig_resolves(self, snakemake_available, repo_root, test_options):
        """Test that 24nt plus-strand bigwig target resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_24NT_PLUS)
        assert result.returncode == 0, f"Dry-run failed for 24nt plus: {result.stderr}"

    def test_21nt_minus_bigwig_resolves(self, snakemake_available, repo_root, test_options):
        """Test that 21nt minus-strand bigwig target resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_MINUS)
        assert result.returncode == 0, f"Dry-run failed for 21nt minus: {result.stderr}"

    def test_filter_size_rule_in_dag(self, snakemake_available, repo_root, test_options):
        """A replicate's sized tracks filter the condensed BAM by size in the
        cache job (track_srna); filter_size_srna_sample serves merging only."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "track_srna" in output and "awk -v n=21 '(length($10) == n)" in output
        assert "filter_size_srna_sample" not in output


# ===========================================================================
# TestReplicateMerging
# ===========================================================================

class TestReplicateMerging:
    """Test replicate merging rules for sRNA samples with multiple replicates."""

    def test_wt_two_reps_trigger_merging(self, snakemake_available, repo_root, test_options):
        """WT has 2 reps -- merged replicate rules should appear."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_MERGED_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        output = result.stdout + result.stderr
        assert "merging_srna_replicates" in output, \
            "sRNA with 2 reps should trigger merging_srna_replicates rule"

    def test_mutant_two_reps_trigger_merging(self, snakemake_available, repo_root, test_options):
        """mutant has 2 reps -- merged replicate rules should appear."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, MUTANT_MERGED_21NT_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        output = result.stdout + result.stderr
        assert "merging_srna_replicates" in output, \
            "sRNA with 2 reps should trigger merging_srna_replicates rule"


# ===========================================================================
# TestWildcardResolution
# ===========================================================================

class TestWildcardResolution:
    """Test wildcard resolution for sRNA samples."""

    def test_wt_rep1_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for WT rep1 at various sizes."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__21nt__plus.bw",
            f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__22nt__minus.bw",
            f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__24nt__plus.bw",
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"

    def test_mutant_rep1_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for mutant rep1."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        target = f"{_OUTPUT_DIR}/sRNA/tracks/mutant_sRNA_rep1__{_G}__21nt__plus.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode == 0, f"Wildcard resolution failed for mutant: {result.stderr}"

    def test_mutant2_rep1_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for mutant2 rep1."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        target = f"{_OUTPUT_DIR}/sRNA/tracks/mutant2_sRNA_rep1__{_G}__21nt__plus.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode == 0, f"Wildcard resolution failed for mutant2: {result.stderr}"

    def test_size_stats_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that size stats target resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_SIZE_STATS)
        assert result.returncode == 0, f"Wildcard resolution failed for size stats: {result.stderr}"

    def test_cluster_bed_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that cluster BED target resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, WT_REP1_CLUSTERS)
        assert result.returncode == 0, f"Wildcard resolution failed for cluster BED: {result.stderr}"


# ===========================================================================
# TestDAGStructure
# ===========================================================================

class TestDAGStructure:
    """Test DAG generation and structure for sRNA workflow."""

    def test_dag_generation_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that DAG can be generated."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, WT_REP1_21NT_PLUS)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        assert len(result.stdout) > 0, "DAG output is empty"

    def test_dag_contains_srna_rules(self, snakemake_available, repo_root, test_options):
        """Test that DAG contains sRNA-specific rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, WT_REP1_21NT_PLUS)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        dag_output = result.stdout
        for rule in ("map_srna", "track_srna", "link_track"):
            assert rule in dag_output, f"Rule '{rule}' not found in sRNA DAG"

    def test_dag_rule_dependencies(self, snakemake_available, repo_root, test_options):
        """Test that DAG shows correct rule dependencies."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, WT_REP1_21NT_PLUS)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        assert "->" in result.stdout, "DAG should contain rule dependencies"


# ===========================================================================
# TestErrorHandling
# ===========================================================================

class TestErrorHandling:
    """Test error handling for invalid configurations."""

    def test_missing_sample_target(self, snakemake_available, repo_root, test_options):
        """Test that requesting a target for a non-existent sample fails gracefully."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        target = f"{_OUTPUT_DIR}/sRNA/tracks/nonexistent_sample__21nt__plus.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode != 0, "Should fail for non-existent sample"

    def test_invalid_strand(self, snakemake_available, repo_root, test_options):
        """Test that an invalid strand label fails."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        target = f"{_OUTPUT_DIR}/sRNA/tracks/WT_sRNA_rep1__{_G}__21nt__invalid_strand.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode != 0, "Should fail for invalid strand"


class TestShortStackOutputNamesMatchAligner:
    """ShortStack names its files and condensed reads after the read file.

    In the sample cache that file is linked under the UID, so nothing there
    carries a sample name; the results-side link of the condensed BAM is
    named clean__{mapped_name}_condensed.bam, which the joint ShortStack run
    turns into its Counts.txt column names (#71). A dry-run cannot run
    ShortStack, so check the commands.
    """

    @pytest.fixture(scope="class")
    @classmethod
    def shell_text(cls, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, WT_REP1_CLUSTERS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        return result.stdout + result.stderr

    def test_read_file_is_named_by_uid(self, shell_text):
        fastqs = re.findall(r"--readfile (\S+)", shell_text)
        assert fastqs, "no ShortStack call found"
        for f in fastqs:
            assert re.fullmatch(r'"\$work/s[0-9a-z]{8}\.fastq\.gz"', f), f

    def test_condensed_bam_link_is_genome_qualified(self, shell_text):
        assert f"mapped/WT_sRNA_rep1__{_G}/clean__WT_sRNA_rep1__{_G}_condensed.bam" in shell_text
