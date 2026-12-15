"""
Integration tests for S. pombe multi-assay workflow using Snakemake dry-run.

These tests verify that the Snakemake DAG can be correctly built and wildcards
resolved for all four assay types without actually executing the rules.

Test samples (from test_samples_pombe.tsv):
  ChIP_broad (7): WT/dcr1 x H3K9me2/me3 + 1 shared WCE, PE
  ChIP_narrow (3): veg H3K4me3 x 2 reps + Input, SE
  RNAseq (4): WT/dcr1 x 2 reps, SE
  sRNA (3): WT x 2 reps + dcr1 x 1 rep, SE

Output paths use Sample_ID directly for per-replicate files.
Analysis-level names use build_analysis_name():
  {Assay}__{levels_label}__{IP_target}__{Genome} (empty parts omitted)
"""

import re

import pytest
from pathlib import Path

from tests.integration.conftest import (
    control_plan, load_output_dir, run_snakemake_dryrun, run_snakemake_dag,
)


# Mark all tests in this module as integration tests
pytestmark = pytest.mark.integration

_OUTPUT_DIR = load_output_dir("test_options_pombe.yaml")


# ---------------------------------------------------------------------------
# Target path constants (derived from test_samples_pombe.tsv)
# ---------------------------------------------------------------------------

# Per-replicate targets
CHIP_BROAD_TARGET = f"{_OUTPUT_DIR}/ChIP/tracks/coverage__WT_ChIP_H3K9me2_rep1__Spombe.bw"
CHIP_BROAD_TARGET_REP2 = f"{_OUTPUT_DIR}/ChIP/tracks/coverage__WT_ChIP_H3K9me2_rep2__Spombe.bw"
CHIP_NARROW_TARGET = f"{_OUTPUT_DIR}/ChIP/tracks/coverage__WT_ChIP_H3K4me3_rep1__Spombe.bw"
RNA_TARGET = f"{_OUTPUT_DIR}/RNA/mapped/final__WT_RNA_rep1__Spombe.bam"
SRNA_TARGET = f"{_OUTPUT_DIR}/sRNA/mapped/WT_sRNA_rep1__Spombe/Results.txt"

# Control sample targets
INPUT_BROAD_TARGET = f"{_OUTPUT_DIR}/ChIP/tracks/coverage__WT_ChIP_WCE_rep1__Spombe.bw"
INPUT_NARROW_TARGET = f"{_OUTPUT_DIR}/ChIP/tracks/coverage__WT_ChIP_Input_rep1__Spombe.bw"

# Analysis-level names (Assay__levels_label__IP_target__Genome)
CHIP_BROAD_ANALYSIS = "ChIP_broad__WT__H3K9me2__Spombe"
CHIP_NARROW_ANALYSIS = "ChIP_narrow__WT__H3K4me3__Spombe"
RNA_ANALYSIS_WT = "RNAseq__WT__Spombe"
SRNA_ANALYSIS_WT = "sRNA__WT__Spombe"

# PCA matrix over the ChIP BAM tracks (issue #50)
CHIP_PCA_TARGET = f"{_OUTPUT_DIR}/combined/matrix/pca_matrix__ChIP__test_pombe__Spombe.npz"

# Env checkpoint targets
CHIP_CHECKPOINT = f"{_OUTPUT_DIR}/ChIP/chkpts/ChIP_analysis__test_pombe__Spombe.done"
RNA_CHECKPOINT = f"{_OUTPUT_DIR}/RNA/chkpts/RNA_analysis__test_pombe__Spombe.done"
SRNA_CHECKPOINT = f"{_OUTPUT_DIR}/sRNA/chkpts/sRNA_analysis__test_pombe__Spombe.done"
FINAL_CHECKPOINT = f"{_OUTPUT_DIR}/combined/chkpts/final_analysis__test_pombe.done"


@pytest.fixture(scope="module")
def test_options(repo_root):
    """Get the path to the test options file."""
    config_path = repo_root / "tests" / "integration" / "data" / "test_options_pombe.yaml"
    assert config_path.exists(), f"Test options file not found at {config_path}"
    return str(config_path)


class TestPombeDryRunBasic:
    """Basic setup verification tests."""

    def test_snakemake_installed(self, snakemake_available):
        """Test that snakemake is available."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed or not in PATH")

    def test_options_file_exists(self, test_options):
        """Test that the test options file exists."""
        assert Path(test_options).exists()

    def test_sample_file_exists(self, repo_root):
        """Test that the test sample file exists."""
        sample_file = repo_root / "tests" / "integration" / "data" / "test_samples_pombe.tsv"
        assert sample_file.exists()


class TestChIPBroadWorkflow:
    """Test ChIP-seq broad-peak workflow dry-run (PE samples)."""

    def test_chip_broad_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ChIP broad coverage bigwig."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_BROAD_TARGET)

        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_chip_broad_includes_expected_rules(self, snakemake_available, repo_root, test_options):
        """Test that ChIP broad workflow includes PE mapping and broad peak rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_BROAD_TARGET, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        expected_rules = [
            "trim_reads_pe",
            "align_chip",
            "track_coverage",
        ]

        for rule in expected_rules:
            assert rule in output, f"Expected rule '{rule}' not found in dry-run output"

    def test_chip_broad_excludes_se_mapping(self, snakemake_available, repo_root, test_options):
        """Test that PE ChIP broad samples do not trigger SE mapping rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_BROAD_TARGET, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "trim_reads_se" not in output, \
            "SE trimming rule should not appear for PE ChIP broad sample"

    def test_chip_broad_peak_calling(self, snakemake_available, repo_root, test_options):
        """Test that ChIP broad uses PE peak calling with broad mode."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_CHECKPOINT, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "calling_peaks_pe" in output, \
            "PE peak calling rule should be in ChIP broad workflow"
        assert "--broad" in output, \
            "ChIP broad should use --broad flag in MACS2"


class TestChIPNarrowWorkflow:
    """Test ChIP-seq narrow-peak workflow dry-run (SE samples)."""

    def test_chip_narrow_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ChIP narrow coverage bigwig."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_NARROW_TARGET)

        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_chip_narrow_includes_expected_rules(self, snakemake_available, repo_root, test_options):
        """Test that ChIP narrow workflow includes SE mapping rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_NARROW_TARGET, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        expected_rules = [
            "trim_reads_se",
            "align_chip",
            "track_coverage",
        ]

        for rule in expected_rules:
            assert rule in output, f"Expected rule '{rule}' not found in dry-run output"

    def test_chip_narrow_excludes_pe_mapping(self, snakemake_available, repo_root, test_options):
        """Test that SE ChIP narrow samples do not trigger PE mapping rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_NARROW_TARGET, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "trim_reads_pe" not in output, \
            "PE trimming rule should not appear for SE ChIP narrow sample"


class TestRNAseqWorkflow:
    """Test RNA-seq workflow dry-run (SE samples)."""

    def test_rnaseq_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for RNA-seq final BAM."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, RNA_TARGET)

        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_rnaseq_includes_expected_rules(self, snakemake_available, repo_root, test_options):
        """RNA-seq SE reads are fetched, trimmed and aligned in the sample cache."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, RNA_TARGET, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        expected_rules = [
            "fetch_reads_se",
            "trim_reads_se",
            "align_rna",
            "dispatch_rna_alignment",
        ]

        for rule in expected_rules:
            assert rule in output, f"Expected rule '{rule}' not found in dry-run output"

    def test_rnaseq_deg_target(self, snakemake_available, repo_root, test_options):
        """Test that DEG calling dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, RNA_CHECKPOINT, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "call_all_DEGs" in output, \
            "RNA checkpoint should include DEG calling rule"


class TestSmallRNAWorkflow:
    """Test small RNA-seq workflow dry-run (SE samples)."""

    def test_srna_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ShortStack results."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, SRNA_TARGET)

        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_srna_includes_expected_rules(self, snakemake_available, repo_root, test_options):
        """Test that sRNA workflow includes ShortStack and cluster rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, SRNA_CHECKPOINT, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        expected_rules = [
            "map_srna",
            "merging_srna_replicates",
        ]

        for rule in expected_rules:
            assert rule in output, f"Expected rule '{rule}' not found in dry-run output"

    def test_srna_structural_rna_depletion(self, snakemake_available, repo_root, test_options):
        """Test that structural RNA depletion rules are present."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, SRNA_TARGET, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "deplete_structural_rnas" in output, \
            "Structural RNA depletion should be present (on by default)"


class TestControlLinking:
    """Test that ChIP samples correctly resolve their Input controls."""

    def test_chip_broad_resolves_control(self, snakemake_available, repo_root, test_options):
        """Test that ChIP broad workflow references WT Input control in peak calling."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_CHECKPOINT, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "WT_ChIP_WCE_rep1" in output, \
            "ChIP broad workflow should reference WT_ChIP_WCE_rep1 as control"

    def test_chip_narrow_resolves_control(self, snakemake_available, repo_root, test_options):
        """Test that ChIP narrow workflow references WT Input control in peak calling."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_CHECKPOINT, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "WT_ChIP_Input_rep1" in output, \
            "ChIP workflow should reference WT_ChIP_Input_rep1 as control"

    def test_input_control_processed(self, snakemake_available, repo_root, test_options):
        """Test that Input control samples can be processed independently."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, INPUT_BROAD_TARGET)

        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


class TestDAGStructure:
    """Test DAG generation and structure."""

    def test_dag_generation_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that DAG can be generated for final checkpoint."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dag(repo_root, test_options, FINAL_CHECKPOINT)

        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        assert len(result.stdout) > 0, "DAG output is empty"

    def test_dag_contains_all_assay_rules(self, snakemake_available, repo_root, test_options):
        """Test that DAG contains rules from all four assay types."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dag(repo_root, test_options, FINAL_CHECKPOINT)

        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"

        dag_output = result.stdout

        # Rules from each assay type
        assay_rules = {
            "ChIP": "align_chip",
            "RNA": "align_rna",
            "sRNA": "map_srna",
        }

        for assay, rule in assay_rules.items():
            assert rule in dag_output, f"Rule '{rule}' for {assay} not found in DAG"

    def test_dag_has_dependencies(self, snakemake_available, repo_root, test_options):
        """Test that DAG has rule dependencies (edges)."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dag(repo_root, test_options, FINAL_CHECKPOINT)

        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"

        assert "->" in result.stdout, "DAG should contain rule dependencies"


class TestReplicateHandling:
    """Test handling of multiple replicates."""

    def test_chip_broad_replicates_resolve(self, snakemake_available, repo_root, test_options):
        """Test that both ChIP broad H3K9me2 replicates can be resolved."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        for target in [CHIP_BROAD_TARGET, CHIP_BROAD_TARGET_REP2]:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Replicate failed for {target}: {result.stderr}"

    def test_idr_analysis_present(self, snakemake_available, repo_root, test_options):
        """Test that IDR analysis rule is present for replicated ChIP samples."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_CHECKPOINT, ["--printshellcmds"])

        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

        output = result.stdout + result.stderr

        assert "idr_analysis_replicates" in output, \
            "IDR analysis should be present for replicated ChIP samples"

    def test_rna_replicates_resolve(self, snakemake_available, repo_root, test_options):
        """Test that multiple RNA-seq replicates can be resolved."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        targets = [
            f"{_OUTPUT_DIR}/RNA/mapped/final__WT_RNA_rep1__Spombe.bam",
            f"{_OUTPUT_DIR}/RNA/mapped/final__WT_RNA_rep2__Spombe.bam",
        ]

        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Replicate failed for {target}: {result.stderr}"


class TestEnvCheckpoints:
    """Test environment-level checkpoint targets (validates full DAG resolution)."""

    def test_chip_checkpoint(self, snakemake_available, repo_root, test_options):
        """Test that ChIP analysis checkpoint dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, CHIP_CHECKPOINT)

        assert result.returncode == 0, f"ChIP checkpoint failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_rna_checkpoint(self, snakemake_available, repo_root, test_options):
        """Test that RNA analysis checkpoint dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, RNA_CHECKPOINT)

        assert result.returncode == 0, f"RNA checkpoint failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_srna_checkpoint(self, snakemake_available, repo_root, test_options):
        """Test that sRNA analysis checkpoint dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, SRNA_CHECKPOINT)

        assert result.returncode == 0, f"sRNA checkpoint failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_final_checkpoint(self, snakemake_available, repo_root, test_options):
        """Test that final combined checkpoint dry-run succeeds.

        This is the most comprehensive test — it forces Snakemake to resolve
        the entire multi-assay DAG (~257 steps) in dry-run mode.
        """
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, FINAL_CHECKPOINT)

        assert result.returncode == 0, f"Final checkpoint failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


class TestMapOnly:
    """Test intermediate target rules."""

    def test_map_only_target(self, snakemake_available, repo_root, test_options):
        """Test that map_only target dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, "map_only")

        assert result.returncode == 0, f"map_only failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_coverage_chip_target(self, snakemake_available, repo_root, test_options):
        """Test that coverage_chip target dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, "coverage_chip")

        assert result.returncode == 0, f"coverage_chip failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


ALL_MATRIX_TARGET = f"{_OUTPUT_DIR}/combined/matrix/final_matrix_regions__all__test_pombe__Spombe__all_genes.gz"


class TestAllEnvMatrix:
    """The `all` env's matrix is joined from the most and mC matrices, never
    computed from the bigwigs with the non-mC options (which zero-fill mC)."""

    def test_all_matrix_is_joined_from_most(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, ALL_MATRIX_TARGET, ["--debug-dag"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        assert "rule joining_all_matrix:" in out
        # pombe has no mC: the join takes the most matrix alone.
        lines = out.splitlines()
        i = next(i for i, l in enumerate(lines) if l.strip() == "rule joining_all_matrix:")
        inputs = next(l for l in lines[i + 1:i + 6] if l.strip().startswith("input:"))
        assert "final_matrix_regions__most__" in inputs
        assert "__mC__" not in inputs
        # No per-strand computeMatrix run for the all env.
        assert not re.search(r"matrix_regions__all__\S*__(unstranded|plus|minus|nostrand)\.gz", out)


    def test_combined_heatmap_reads_the_joined_matrix(self, snakemake_available, repo_root,
                                                      test_options):
        """The default heatmap (Heatmap__..__all__) is drawn in R from the all
        matrix, not from a second join or a sorted mC matrix."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")

        result = run_snakemake_dryrun(repo_root, test_options, ALL_HEATMAP_TARGET, ["--debug-dag"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        for rule in ("plotting_heatmap_on_targetfile", "computing_matrix_scales",
                     "joining_all_matrix"):
            assert f"rule {rule}:" in out
        assert "sort_heatmap" not in out and "sorted_final_matrix" not in out


ALL_HEATMAP_TARGET = f"{_OUTPUT_DIR}/combined/plots/Heatmap__regions__all__test_pombe__Spombe__all_genes.pdf"


def _pca_rule_inputs(debug_dag_output):
    """Extract the input file list of the summarize_tracks_pca job.

    `--debug-dag` prints each resolved job as a `rule <name>:` block whose
    `input:` line is a comma-separated file list.
    """
    lines = debug_dag_output.splitlines()
    for i, line in enumerate(lines):
        if line.strip().startswith("rule summarize_tracks_pca:"):
            for follow in lines[i + 1:i + 6]:
                stripped = follow.strip()
                if stripped.startswith("input:"):
                    return [f.strip() for f in
                            stripped[len("input:"):].split(",") if f.strip()]
    return []


class TestPCATracks:
    """The ChIP/ATAC PCA summarizes the replicates' coverage bigwigs (CPM by
    default), not raw BAM counts, which put the deepest library alone on PC1."""

    def test_chip_pca_reads_every_replicate_coverage_track(self, snakemake_available,
                                                            repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CHIP_PCA_TARGET, ["--debug-dag"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        inputs = _pca_rule_inputs(result.stdout + result.stderr)
        assert inputs, "summarize_tracks_pca job not found in the DAG"
        assert all(re.search(r"/ChIP/tracks/coverage__[^/]+__Spombe\.bw$", f) for f in inputs), inputs
        # every ChIP row of the sheet, controls included
        assert len(inputs) == 10

    def test_no_all_chip_pca_without_atac(self, snakemake_available, repo_root, test_options):
        """pombe has ChIP and no ATAC: PCA__all_chip__ would repeat PCA__ChIP__."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, None, ["--debug-dag"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        assert "PCA__ChIP__test_pombe__Spombe.pdf" in out
        assert "PCA__all_chip__" not in out


class TestRegionGroupTargets:
    """Several BED files as region groups of one heatmap/metaplot (epicc output
    --input-file a.bed,b.bed, a list in heatmap_target_file): one computeMatrix
    job per strand pass with regions, every file in it, and the profile rule
    drawing its three plots."""

    def _options(self, tmp_path, test_options, files, labels=None):
        import yaml
        cfg = yaml.safe_load(Path(test_options).read_text())
        cfg["heatmap_target_file"] = [str(f) for f in files]
        if labels is not None:
            cfg["heatmap_target_labels"] = labels
        cfg["heatmap_target_file_label"] = "groups"
        out = tmp_path / "opts.yaml"
        out.write_text(yaml.safe_dump(cfg))
        return str(out)

    def _bed(self, path, lines, header, strands):
        path.write_text("".join(line + "\n" for line in lines))
        # What has_header and is_stranded write; present, so the checkpoints
        # don't need to run for the plan to resolve.
        Path(f"{path}.header").write_text(header + "\n")
        Path(f"{path}.stranded").write_text(strands + "\n")
        return path

    @pytest.mark.parametrize("plot", ["Heatmap", "Profile"])
    def test_groups_from_several_files(self, snakemake_available, repo_root, test_options,
                                       tmp_path, plot):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        a = self._bed(tmp_path / "up.bed", ["# up genes", "I\t1000\t2000\tg1\t0\t+",
                                            "I\t3000\t4000\tg2\t0\t-"], "no", "plus minus")
        b = self._bed(tmp_path / "loci.bed", ["I\t5000\t6000"], "no", "nostrand")
        opts = self._options(tmp_path, test_options, [a, b])
        target = f"{_OUTPUT_DIR}/combined/plots/{plot}__regions__ChIP__test_pombe__Spombe__groups.pdf"
        result = run_snakemake_dryrun(repo_root, opts, target, ["--debug-dag"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        passes = set(re.findall(r"matrix_regions__ChIP__test_pombe__Spombe__groups__(\w+)\.gz", out))
        assert passes == {"plus", "minus", "nostrand"}
        if plot == "Profile":
            assert "Profile_permark__regions__ChIP__test_pombe__Spombe__groups.pdf" in out

    def test_strand_check_runs(self, snakemake_available, repo_root, test_options, tmp_path):
        """has_header and is_stranded for real (local run blocks, no conda)."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        from conftest import _run_planning
        bed = tmp_path / "genes.bed"
        bed.write_text("# notes\nI\t1000\t2000\tg1\t0\t+\nI\t3000\t4000\tg2\t0\t.\n")
        opts = self._options(tmp_path, test_options, [bed])
        result = _run_planning([], repo_root, opts, f"{bed}.stranded")
        assert result.returncode == 0, result.stderr
        assert Path(f"{bed}.stranded").read_text().split() == ["plus", "nostrand"]

    def test_a_check_older_than_its_file_is_rerun(self, snakemake_available, repo_root,
                                                  test_options, tmp_path):
        """Snakemake reruns is_stranded when the BED was edited after it."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        import os
        from conftest import _run_planning
        a = self._bed(tmp_path / "up.bed", ["I\t1000\t2000\tg1\t0\t+"], "no", "nostrand")
        os.utime(f"{a}.stranded", (1, 1))
        os.utime(f"{a}.header", (1, 1))
        opts = self._options(tmp_path, test_options, [a])
        result = _run_planning([], repo_root, opts, f"{a}.stranded")
        assert result.returncode == 0, result.stderr
        assert Path(f"{a}.stranded").read_text().split() == ["plus"]

    def test_a_check_of_the_old_format_is_worked_out_again(self, snakemake_available, repo_root,
                                                           test_options, tmp_path):
        """A check newer than its file but holding an old verdict ('stranded')
        doesn't stop the run: the classes come from the file again."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        a = self._bed(tmp_path / "up.bed", ["I\t1000\t2000\tg1\t0\t+",
                                            "I\t3000\t4000\tg2\t0\t-"], "no", "stranded")
        b = self._bed(tmp_path / "loci.bed", ["I\t5000\t6000"], "no", "nostrand")
        opts = self._options(tmp_path, test_options, [a, b])
        target = f"{_OUTPUT_DIR}/combined/plots/Heatmap__regions__ChIP__test_pombe__Spombe__groups.pdf"
        result = run_snakemake_dryrun(repo_root, opts, target, ["--debug-dag"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        passes = set(re.findall(r"matrix_regions__ChIP__test_pombe__Spombe__groups__(\w+)\.gz", out))
        assert passes == {"plus", "minus", "nostrand"}

    def test_region_labels_checked_when_drawn(self, snakemake_available, repo_root,
                                              test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        a = self._bed(tmp_path / "up.bed", ["I\t1000\t2000\tg1\t0\t+"], "no", "plus")
        b = self._bed(tmp_path / "loci.bed", ["I\t5000\t6000"], "no", "nostrand")
        target = f"{_OUTPUT_DIR}/combined/plots/Heatmap__regions__ChIP__test_pombe__Spombe__groups.pdf"
        bad = self._options(tmp_path, test_options, [a, b], ["only one"])
        result = run_snakemake_dryrun(repo_root, bad, target)
        assert result.returncode != 0
        assert "1 region label(s) for 2 target file(s)" in result.stdout + result.stderr
        good = self._options(tmp_path, test_options, [a, b], ["Up genes", "Loci"])
        result = run_snakemake_dryrun(repo_root, good, target)
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        # the string form drops a blank entry, as --region-labels does
        blank = self._options(tmp_path, test_options, [a, b], "Up genes,,Loci")
        result = run_snakemake_dryrun(repo_root, blank, target)
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"

    def test_region_groups_checked_only_when_drawn(self, snakemake_available, repo_root,
                                                   test_options, tmp_path):
        """Clashing default names stop a run that draws the target with a
        message, not a traceback; a run that doesn't draw it isn't stopped
        (Evan's review of #167)."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        (tmp_path / "up").mkdir()
        (tmp_path / "down").mkdir()
        a = self._bed(tmp_path / "up" / "genes.bed", ["I\t1000\t2000\tg1\t0\t+"], "no", "plus")
        b = self._bed(tmp_path / "down" / "genes.bed", ["I\t5000\t6000\tg2\t0\t-"], "no", "minus")
        opts = self._options(tmp_path, test_options, [a, b])
        target = f"{_OUTPUT_DIR}/combined/plots/Heatmap__regions__ChIP__test_pombe__Spombe__groups.pdf"
        result = run_snakemake_dryrun(repo_root, opts, target)
        assert result.returncode != 0
        out = result.stdout + result.stderr
        assert "Region groups would share a name: genes" in out and "Traceback" not in out
        # the whole run (default targets) never reads heatmap_target_file
        bad = self._options(tmp_path, test_options, [a, b], ["only one"])
        result = run_snakemake_dryrun(repo_root, bad, None)
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"


class TestSingleReplicatePseudoControls:
    """A single-replicate IP's pseudo-replicates derive their control from
    the control its row names (its final call's), not from a merged control:
    dcr1 H3K9me2 has one replicate, against WT WCE rep1."""

    IP = "dcr1_ChIP_H3K9me2_rep1__Spombe"
    CTRL = "WT_ChIP_WCE_rep1__Spombe"

    def _plan(self, repo_root, mode=None):
        options = str(repo_root / "tests" / "integration" / "data" / "test_options_pombe.yaml")
        extra = ["--printshellcmds"] + (["--config", f"pseudorep_control={mode}"] if mode else [])
        result = run_snakemake_dryrun(repo_root, options, None, extra, timeout=300)
        assert result.returncode == 0, f"Dry-run failed: {result.stderr[-2000:]}"
        return control_plan(result.stdout + result.stderr)

    def test_matched_samples_its_own_control(self, snakemake_available, repo_root):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        _, _, calls, matched = self._plan(repo_root)
        for ft in ("pseudo1", "pseudo2"):
            out = f"matchedctrl_{ft}__{self.IP}.bam"
            assert matched[out] == (f"{ft}__{self.IP}.bam", f"final__{self.CTRL}.bam")
            assert (f"{ft}__{self.IP}.bam", out) in calls
        assert (f"final__{self.IP}.bam", f"final__{self.CTRL}.bam") in calls

    def test_halves_split_its_own_control(self, snakemake_available, repo_root):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        _, splits, calls, _ = self._plan(repo_root, "halves")
        assert splits[f"pseudo1__{self.CTRL}"] == f"final__{self.CTRL}.bam"
        assert (f"pseudo2__{self.IP}.bam", f"pseudo2__{self.CTRL}.bam") in calls
