"""
Integration tests for ChIP-seq workflows using Snakemake dry-run.

These tests verify that the Snakemake DAG can be correctly built and wildcards
resolved for ChIP_broad and ChIP_narrow assay types without executing rules.

Test samples (from test_samples_ChIP.tsv):
  ChIP_broad (H3K9me2):
    WT_ChIP_H3K9me2_rep1        ChIP_broad   PE   genotype:WT       (ctrl: WT_ChIP_WCE_rep1)
    WT_ChIP_H3K9me2_rep2        ChIP_broad   PE   genotype:WT       (ctrl: WT_ChIP_WCE_rep2)
    mutant_ChIP_H3K9me2_rep1    ChIP_broad   PE   genotype:mutant   (ctrl: mutant_ChIP_WCE_rep1)
    mutant_ChIP_H3K9me2_rep2    ChIP_broad   PE   genotype:mutant   (ctrl: mutant_ChIP_WCE_rep1)
    WT_ChIP_WCE_rep1            ChIP_broad   PE   genotype:WT       (control)
    WT_ChIP_WCE_rep2            ChIP_broad   PE   genotype:WT       (control)
    mutant_ChIP_WCE_rep1        ChIP_broad   PE   genotype:mutant   (control)
    mutant_ChIP_WCE_rep2        ChIP_broad   PE   genotype:mutant   (control)
  ChIP_narrow (H3K4me3):
    WT_ChIP_H3K4me3_rep1        ChIP_narrow  SE   genotype:WT       (ctrl: WT_ChIP_Input_rep1)
    WT_ChIP_H3K4me3_rep2        ChIP_narrow  SE   genotype:WT       (ctrl: WT_ChIP_Input_rep1)
    mutant_ChIP_H3K4me3_rep1    ChIP_narrow  SE   genotype:mutant   (ctrl: WT_ChIP_Input_rep1)
    mutant_ChIP_H3K4me3_rep2    ChIP_narrow  SE   genotype:mutant   (ctrl: WT_ChIP_Input_rep1)
    WT_ChIP_Input_rep1          ChIP_narrow  SE   genotype:WT       (control)
    mutant_ChIP_Input_rep1      ChIP_narrow  SE   genotype:mutant   (control)
"""

import re
import shutil

import pytest
from pathlib import Path

from tests.integration.conftest import (
    control_plan, load_output_dir, run_snakemake_dryrun, run_snakemake_dag,
)


# Mark all tests in this module as integration tests
pytestmark = pytest.mark.integration

_OUTPUT_DIR = load_output_dir("test_options_ChIP.yaml")


# ---------------------------------------------------------------------------
# Target path constants
# ---------------------------------------------------------------------------

# Per-replicate bigwig targets (FC__final__{sample_name}.bw)
BROAD_PE_BIGWIG = f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__WT_ChIP_H3K9me2_rep1__test_genome.bw"
NARROW_SE_BIGWIG = f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__WT_ChIP_H3K4me3_rep1__test_genome.bw"

# Per-replicate peak targets
BROAD_PE_PEAKS = f"{_OUTPUT_DIR}/ChIP/peaks/peaks_pe__final__WT_ChIP_H3K9me2_rep1__test_genome_peaks.broadPeak"
NARROW_SE_PEAKS = f"{_OUTPUT_DIR}/ChIP/peaks/peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks.narrowPeak"

# Analysis-level names (Assay__levels_label__IP_target__Genome)
BROAD_WT_ANALYSIS = "ChIP_broad__WT__H3K9me2__test_genome"
BROAD_MUTANT_ANALYSIS = "ChIP_broad__mutant__H3K9me2__test_genome"
NARROW_WT_ANALYSIS = "ChIP_narrow__WT__H3K4me3__test_genome"

# Analysis-level targets
BROAD_MERGED_BIGWIG = f"{_OUTPUT_DIR}/ChIP/tracks/FC__merged__{BROAD_WT_ANALYSIS}.bw"
BROAD_SELECTED_PEAKS = f"{_OUTPUT_DIR}/ChIP/peaks/selected_peaks__{BROAD_WT_ANALYSIS}.bedPeak"
NARROW_SELECTED_PEAKS = f"{_OUTPUT_DIR}/ChIP/peaks/selected_peaks__{NARROW_WT_ANALYSIS}.bedPeak"

# Differential peaks (MAnorm) target
DIFF_PEAKS_TARGET = f"{_OUTPUT_DIR}/ChIP/peaks/{BROAD_WT_ANALYSIS}_vs_{BROAD_MUTANT_ANALYSIS}/{BROAD_WT_ANALYSIS}_vs_{BROAD_MUTANT_ANALYSIS}_all_MAvalues.xls"


@pytest.fixture(scope="module")
def test_options(repo_root):
    """Get the path to the test options file."""
    config_path = repo_root / "tests" / "integration" / "data" / "test_options_ChIP.yaml"
    assert config_path.exists(), f"Test options file not found at {config_path}"
    return str(config_path)


# ===========================================================================
# TestBasic
# ===========================================================================

class TestBasic:
    """Basic sanity checks for the ChIP test configuration."""

    def test_snakemake_installed(self, snakemake_available):
        """Test that snakemake is available."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed or not in PATH")

    def test_options_file_exists(self, test_options):
        """Test that the test options file exists."""
        assert Path(test_options).exists()

    def test_sample_file_exists(self, repo_root):
        """Test that the test sample file exists."""
        sample_file = repo_root / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
        assert sample_file.exists()


# ===========================================================================
# TestChIPBroadWorkflow
# ===========================================================================

class TestChIPBroadWorkflow:
    """Test ChIP_broad (H3K9me2) PE workflow dry-run."""

    def test_broad_pe_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ChIP_broad PE bigwig target."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, BROAD_PE_BIGWIG)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_broad_pe_trims_and_aligns_in_the_tree(self, snakemake_available, repo_root, test_options):
        """Test that ChIP_broad PE workflow trims PE reads and aligns in the UID tree."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, BROAD_PE_BIGWIG, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "trim_reads_pe" in output and "align_chip" in output, \
            "ChIP_broad PE should use trim_reads_pe and align_chip"
        assert "/sample_cache/s" in output, "ChIP alignment should be in the UID tree"

    def test_broad_pe_peaks_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ChIP_broad PE peak target."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, BROAD_PE_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


# ===========================================================================
# TestChIPNarrowWorkflow
# ===========================================================================

class TestChIPNarrowWorkflow:
    """Test ChIP_narrow (H3K4me3) SE workflow dry-run."""

    def test_narrow_se_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ChIP_narrow SE bigwig target."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, NARROW_SE_BIGWIG)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_narrow_se_trims_and_aligns_in_the_tree(self, snakemake_available, repo_root, test_options):
        """Test that ChIP_narrow SE workflow trims SE reads and aligns in the UID tree."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, NARROW_SE_BIGWIG, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "trim_reads_se" in output and "align_chip" in output, \
            "ChIP_narrow SE should use trim_reads_se and align_chip"

    def test_narrow_se_peaks_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for ChIP_narrow SE peak target."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, NARROW_SE_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


# ===========================================================================
# TestReplicateMerging
# ===========================================================================

class TestReplicateMerging:
    """Test replicate merging rules for assays with multiple replicates."""

    def test_broad_two_reps_trigger_merging(self, snakemake_available, repo_root, test_options):
        """WT H3K9me2 has 2 reps -- merging_bam_replicates should appear."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, BROAD_MERGED_BIGWIG, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        output = result.stdout + result.stderr
        assert "merging_bam_replicates" in output, \
            "ChIP_broad with 2 reps should trigger merging_bam_replicates rule"

    def test_selected_peaks_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that selected_peaks target for broad WT succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, BROAD_SELECTED_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_narrow_selected_peaks_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that selected_peaks target for narrow WT succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, NARROW_SELECTED_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_idr_peaks_are_made_for_a_full_run(self, snakemake_available, repo_root, test_options):
        """idr_peaks__<sample>.<type>Peak, from the IDR regions and the last
        replicate's peaks, is one of the targets."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, None, ["--printshellcmds"], timeout=300)
        output = result.stdout + result.stderr
        assert result.returncode == 0, output
        made = re.findall(r'bedtools intersect -a "(\S+)" -b "(\S+)" -u > "(\S+)"', output)
        made = {tuple(p.rsplit("/", 1)[-1] for p in m) for m in made}
        assert ("peaks_pe__final__WT_ChIP_H3K9me2_rep2__test_genome_peaks.broadPeak",
                f"idr_peaks__{BROAD_WT_ANALYSIS}.bed", f"idr_peaks__{BROAD_WT_ANALYSIS}.broadPeak") in made
        assert ("peaks_se__final__WT_ChIP_H3K4me3_rep2__test_genome_peaks.narrowPeak",
                f"idr_peaks__{NARROW_WT_ANALYSIS}.bed", f"idr_peaks__{NARROW_WT_ANALYSIS}.narrowPeak") in made

    @pytest.mark.parametrize("on", [True, False])
    def test_peak_stats_with_and_without_fingerprints(self, snakemake_available, repo_root, test_options, on):
        """The peak statistics gather the fingerprint's log only when
        chip_fingerprint_plots makes one."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, f"{_OUTPUT_DIR}/ChIP/reports/summary_ChIP_peak_stats_{BROAD_WT_ANALYSIS}.txt",
            ["--config", f"chip_fingerprint_plots={str(on).lower()}"])
        output = result.stdout + result.stderr
        assert result.returncode == 0, output
        assert ("make_fingerprint_plot" in output) is on


# ===========================================================================
# TestDifferentialPeaks
# ===========================================================================

class TestDifferentialPeaks:
    """Test MAnorm pairwise differential peak analysis (WT vs mutant H3K9me2)."""

    def test_diff_peaks_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that MAnorm dry-run succeeds for WT vs mutant H3K9me2."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, DIFF_PEAKS_TARGET)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_diff_peaks_includes_manorm(self, snakemake_available, repo_root, test_options):
        """Test that differential peaks workflow includes perform_pairwise_diff_peaks."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, DIFF_PEAKS_TARGET, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "perform_pairwise_diff_peaks" in output, \
            "Differential peaks should include perform_pairwise_diff_peaks rule"


# ===========================================================================
# TestWildcardResolution
# ===========================================================================

class TestWildcardResolution:
    """Test wildcard resolution for various ChIP sample and target combinations."""

    def test_broad_pe_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for broad PE samples."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__WT_ChIP_H3K9me2_rep1__test_genome.bw",
            f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__WT_ChIP_H3K9me2_rep2__test_genome.bw",
            f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__mutant_ChIP_H3K9me2_rep1__test_genome.bw",
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"

    def test_narrow_se_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for narrow SE samples."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__WT_ChIP_H3K4me3_rep1__test_genome.bw",
            f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__WT_ChIP_H3K4me3_rep2__test_genome.bw",
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"

    def test_peak_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that peak file wildcards resolve for both broad and narrow."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            f"{_OUTPUT_DIR}/ChIP/peaks/peaks_pe__final__WT_ChIP_H3K9me2_rep1__test_genome_peaks.broadPeak",
            f"{_OUTPUT_DIR}/ChIP/peaks/peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks.narrowPeak",
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"

    def test_analysis_level_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that analysis-level targets resolve."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            BROAD_MERGED_BIGWIG,
            BROAD_SELECTED_PEAKS,
            NARROW_SELECTED_PEAKS,
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"


# ===========================================================================
# TestDAGStructure
# ===========================================================================

class TestDAGStructure:
    """Test DAG generation and structure for ChIP-seq rules."""

    def test_dag_generation_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that DAG can be generated."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, BROAD_PE_BIGWIG)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        assert len(result.stdout) > 0, "DAG output is empty"

    def test_dag_contains_chip_rules(self, snakemake_available, repo_root, test_options):
        """Test that DAG for a ChIP target contains ChIP-specific rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, BROAD_PE_BIGWIG)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        dag_output = result.stdout
        for rule in ("align_chip", "dispatch_final_bam", "make_bigwig_chip"):
            assert rule in dag_output, f"Rule '{rule}' not found in ChIP DAG"

    def test_dag_rule_dependencies(self, snakemake_available, repo_root, test_options):
        """Test that DAG shows correct rule dependencies."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, BROAD_PE_BIGWIG)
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
        target = f"{_OUTPUT_DIR}/ChIP/tracks/FC__final__nonexistent_sample.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode != 0, "Should fail for non-existent sample"


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not on PATH")
class TestMotifs:
    """meme-chip gets motif_params.meme_nmotifs (default 3, MEME-ChIP's own)
    and, only when set, motif_params.streme_nmotifs; by default STREME runs to
    its p-value threshold, uncapped, as meme-chip does on its own.
    No -meme-p: bioconda's MEME has no MPI, so it would only hold idle cores."""

    TARGET = f"{_OUTPUT_DIR}/ChIP/chkpts/motifs__selected_peaks__{NARROW_WT_ANALYSIS}.done"

    def test_default_motif_counts(self, repo_root, test_options):
        result = run_snakemake_dryrun(repo_root, test_options, self.TARGET, ["--printshellcmds"])
        assert result.returncode == 0, result.stderr[-3000:]
        assert "-meme-nmotifs 3" in result.stdout
        assert "-streme-nmotifs" not in result.stdout
        assert "-meme-p" not in result.stdout

    def test_meme_nmotifs_option(self, repo_root, test_options):
        result = run_snakemake_dryrun(repo_root, test_options, self.TARGET,
                                      ["--printshellcmds", "--config", "motif_params={'meme_nmotifs': 5}"])
        assert result.returncode == 0, result.stderr[-3000:]
        assert "-meme-nmotifs 5" in result.stdout

    def test_streme_nmotifs_option(self, repo_root, test_options):
        result = run_snakemake_dryrun(repo_root, test_options, self.TARGET,
                                      ["--printshellcmds", "--config",
                                       "motif_params={'streme_nmotifs': 8}"])
        assert result.returncode == 0, result.stderr[-3000:]
        assert "-meme-nmotifs 3 -streme-nmotifs 8" in result.stdout

    def test_bad_value_stops_the_run(self, repo_root, test_options):
        result = run_snakemake_dryrun(repo_root, test_options, self.TARGET,
                                      ["--config", "motif_params={'streme_nmotifs': -1}"])
        assert result.returncode != 0
        assert "motif_params.streme_nmotifs must be a whole number" in result.stderr

    def test_allreps_plans(self, repo_root, test_options):
        """motifs_allreps plans a motif analysis per replicate, named after
        its mapped_name."""
        result = run_snakemake_dryrun(repo_root, test_options, extra_args=[
            "--printshellcmds", "--config", "motifs=True", "motifs_allreps=True"])
        assert result.returncode == 0, result.stderr[-3000:]
        peaks = "peaks_se__final__WT_ChIP_H3K4me3_rep1__test_genome_peaks"
        # the motif job's own input line (find_motifs_in_file)
        assert re.search(rf'peakfile="[^"]*/ChIP/peaks/{re.escape(peaks)}\.narrowPeak"',
                         result.stdout), result.stdout[-3000:]

    # snakemake --config keeps `false` a string: read as a switch, it is off
    @pytest.mark.parametrize("off", ["False", "false"])
    def test_allreps_needs_motifs(self, repo_root, test_options, off):
        """motifs_allreps only adds per-replicate motifs to motifs: with motifs
        off it plans no motif job and says it is ignored."""
        result = run_snakemake_dryrun(repo_root, test_options, extra_args=[
            "--printshellcmds", "--config", f"motifs={off}", "motifs_allreps=True"])
        assert result.returncode == 0, result.stderr[-3000:]
        assert "motifs_allreps is ignored" in result.stderr
        assert "peakfile=" not in result.stdout


class TestChipCallerArgs:
    """ChIP-seq peak calls take chip_callpeaks.params and nothing from
    cut_callpeaks (peak_caller_args), so a CUT&x setting reruns no ChIP-seq
    peak call."""

    def test_macs2_jobs_get_chip_params(self, snakemake_available, repo_root, test_options):
        import re
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, None,
            ["--printshellcmds", "--config", "cut_callpeaks={'epic2_params':'CANARY'}"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        args = re.findall(r'macs_params="([^"]*)"', out)
        assert args, "no peak-calling jobs in the dry-run output"
        assert set(args) == {"--keep-dup all --nomodel"}
        # The snakemake command line is echoed; no job's shell may hold it.
        shells = [l for l in out.splitlines() if "--config" not in l]
        assert not any("CANARY" in l for l in shells)


_PLANS = {}


@pytest.fixture(scope="module")
def plan_for(snakemake_available, repo_root, test_options):
    """control_plan of a full dry-run (shell commands printed) per
    pseudorep_control mode, None for the shipped default."""
    if not snakemake_available:
        pytest.skip("Snakemake not installed")

    def run(mode=None):
        if mode not in _PLANS:
            extra = ["--printshellcmds"]
            if mode:
                extra += ["--config", f"pseudorep_control={mode}"]
            result = run_snakemake_dryrun(repo_root, test_options, None, extra)
            assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
            _PLANS[mode] = control_plan(result.stdout + result.stderr)
        return _PLANS[mode]
    return run


class TestPseudoReplicateControls:
    """A merged IP's calls use the merged control, named after its group and
    never after one replicate, and its pseudo-replicates a control derived
    from it by pseudorep_control. WT H3K9me2's replicates name WCE rep1 and
    rep2 (a control of two replicates); the H3K4me3 IPs name Input rep1
    (one replicate)."""

    G = "test_genome"
    BROAD = f"ChIP_broad__WT__H3K9me2__{G}"
    NARROW = f"ChIP_narrow__WT__H3K4me3__{G}"
    WCE = f"ChIP__WT__WCE__{G}"
    INPUT = f"ChIP__WT__Input__{G}"
    INPUT_REP = f"WT_ChIP_Input_rep1__{G}"

    def test_two_replicate_control_is_merged_under_its_group_name(self, plan_for):
        merges = plan_for()[0]
        assert merges[f"merged__{self.WCE}.bam"] == [
            f"final__WT_ChIP_WCE_rep1__{self.G}.bam",
            f"final__WT_ChIP_WCE_rep2__{self.G}.bam"]

    @pytest.mark.parametrize("mode", [None, "halves", "full"])
    def test_one_replicate_control_is_not_merged(self, plan_for, mode):
        # The H3K4me3 IPs name Input rep1 only: its own final BAM is the
        # control, with no merge job copying it.
        merges = plan_for(mode)[0]
        assert f"merged__{self.INPUT}.bam" not in merges
        assert not [m for m in merges.values()
                    if m == [f"final__WT_ChIP_Input_rep1__{self.G}.bam"]]

    @pytest.mark.parametrize("mode", [None, "halves", "full"])
    def test_no_merged_file_is_named_after_a_replicate(self, plan_for, mode):
        merges, splits, calls, matched = plan_for(mode)
        names = (set(merges) | set(splits.values()) | {c for _, c in calls}
                 | {c for _, c in matched.values()})
        assert not [n for n in names if n.startswith("merged__") and "_rep" in n]

    @pytest.mark.parametrize("mode", [None, "halves", "full"])
    def test_merged_calls_use_the_merged_control(self, plan_for, mode):
        calls = plan_for(mode)[2]
        assert (f"merged__{self.BROAD}.bam", f"merged__{self.WCE}.bam") in calls
        assert (f"merged__{self.NARROW}.bam", f"final__{self.INPUT_REP}.bam") in calls

    @pytest.mark.parametrize("ft", ["pseudo1", "pseudo2"])
    def test_matched_is_the_default(self, plan_for, ft):
        _, splits, calls, matched = plan_for()
        for ip, ctrl in ((self.BROAD, f"merged__{self.WCE}"),
                         (self.NARROW, f"final__{self.INPUT_REP}")):
            out = f"matchedctrl_{ft}__{ip}.bam"
            assert matched[out] == (f"{ft}__{ip}.bam", f"{ctrl}.bam")
            assert (f"{ft}__{ip}.bam", out) in calls
        # no control is split into halves
        assert not [k for k in splits if "WCE" in k or "Input" in k]

    @pytest.mark.parametrize("ft", ["pseudo1", "pseudo2"])
    def test_halves_split_the_merged_control(self, plan_for, ft):
        _, splits, calls, matched = plan_for("halves")
        assert not matched
        assert splits[f"pseudo1__{self.WCE}"] == f"merged__{self.WCE}.bam"
        # a one-replicate control is split from its final BAM
        assert splits[f"pseudo1__{self.INPUT_REP}"] == f"final__{self.INPUT_REP}.bam"
        assert (f"{ft}__{self.BROAD}.bam", f"{ft}__{self.WCE}.bam") in calls
        assert (f"{ft}__{self.NARROW}.bam", f"{ft}__{self.INPUT_REP}.bam") in calls
        # WT WCE has two replicates: no replicate of it is split on its own
        assert not [k for k in splits if "WT_ChIP_WCE_rep" in k]
        # mutant WCE has one: split from its final BAM, as Input rep1 is
        assert splits[f"pseudo1__mutant_ChIP_WCE_rep1__{self.G}"] == \
            f"final__mutant_ChIP_WCE_rep1__{self.G}.bam"

    @pytest.mark.parametrize("ft", ["pseudo1", "pseudo2"])
    def test_full_uses_the_whole_merged_control(self, plan_for, ft):
        _, splits, calls, matched = plan_for("full")
        assert not matched
        assert (f"{ft}__{self.BROAD}.bam", f"merged__{self.WCE}.bam") in calls
        assert not [k for k in splits if "WCE" in k or "Input" in k]

    def test_replicate_calls_keep_their_own_control(self, plan_for):
        calls = plan_for()[2]
        assert (f"final__WT_ChIP_H3K9me2_rep2__{self.G}.bam",
                f"final__WT_ChIP_WCE_rep2__{self.G}.bam") in calls


class TestReplicateNamedMerged:
    """A Replicate_ID of `merged` is a replicate like any other: its calls use
    the control its row names (assign_chip_input tests the name against the
    replicates' mapped names, not parse_sample_name's replicate field)."""

    def test_its_final_call_uses_its_own_control(self, snakemake_available, repo_root,
                                                 test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        src = repo_root / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
        lines = src.read_text().splitlines()
        out = []
        for line in lines:
            f = line.split("\t")
            if len(f) > 6 and f[6] == "H3K9me2" and f[2] == "genotype:WT" and f[3] == "rep2":
                f[3] = "merged"
                line = "\t".join(f)
            out.append(line)
        sheet = tmp_path / "merged_rep.tsv"
        sheet.write_text("\n".join(out) + "\n")
        result = run_snakemake_dryrun(repo_root, test_options, None, [
            "--printshellcmds", "--config", f"sample_file={sheet}"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr[-2000:]}"
        calls = control_plan(result.stdout + result.stderr)[2]
        assert ("final__WT_ChIP_H3K9me2_merged__test_genome.bam",
                "final__WT_ChIP_WCE_rep2__test_genome.bam") in calls


class TestNamedControlsPooled:
    """A merged sample's merged control pools exactly the controls its
    replicates name. With WT H3K9me2 rep1 on WCE rep1 and rep2 on Input
    rep1, that is no whole merge group: `<sample>__controls`, from those two
    BAMs, and its pseudo-replicates' controls are sampled from it."""

    SAMPLE = "ChIP_broad__WT__H3K9me2__test_genome"

    def test_controls_of_two_groups(self, snakemake_available, repo_root,
                                    test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        src = repo_root / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
        out = []
        for line in src.read_text().splitlines():
            f = line.split("\t")
            if len(f) > 7 and f[6] == "H3K9me2" and f[2] == "genotype:WT" and f[3] == "rep2":
                f[7] = "WT_ChIP_Input_rep1"
                line = "\t".join(f)
            out.append(line)
        sheet = tmp_path / "two_groups.tsv"
        sheet.write_text("\n".join(out) + "\n")
        result = run_snakemake_dryrun(repo_root, test_options, None, [
            "--printshellcmds", "--config", f"sample_file={sheet}"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr[-2000:]}"
        merges, _, calls, matched = control_plan(result.stdout + result.stderr)
        pooled = f"merged__{self.SAMPLE}__controls.bam"
        assert merges[pooled] == ["final__WT_ChIP_Input_rep1__test_genome.bam",
                                  "final__WT_ChIP_WCE_rep1__test_genome.bam"]
        assert (f"merged__{self.SAMPLE}.bam", pooled) in calls
        assert matched[f"matchedctrl_pseudo1__{self.SAMPLE}.bam"] == (
            f"pseudo1__{self.SAMPLE}.bam", pooled)
        # WCE rep2 is named by no row now; H3K4me3 keeps the Input group
        assert not [m for m in merges.values()
                    if "final__WT_ChIP_WCE_rep2__test_genome.bam" in m]
        assert ("merged__ChIP_narrow__WT__H3K4me3__test_genome.bam",
                "final__WT_ChIP_Input_rep1__test_genome.bam") in calls


class TestDualRoleControlMergedOnce:
    """A dual-role control (peak-called itself) whose analysis group holds the
    same replicates as its merge group is merged once, under its analysis
    name. Here WT WCE rep1 and rep2 get a Control (Input rep1) and a peak
    type, so WCE is an analysis sample too, and WT H3K9me2 names both."""

    def test_one_merge_of_the_wce_replicates(self, snakemake_available, repo_root,
                                             test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        src = repo_root / "tests" / "integration" / "data" / "test_samples_ChIP.tsv"
        out = []
        for line in src.read_text().splitlines():
            f = line.split("\t")
            if len(f) > 7 and f[6] == "WCE" and f[2] == "genotype:WT":
                f[7] = "WT_ChIP_Input_rep1"
                f[8] = "broad"
                line = "\t".join(f)
            out.append(line)
        sheet = tmp_path / "dual_role.tsv"
        sheet.write_text("\n".join(out) + "\n")
        result = run_snakemake_dryrun(repo_root, test_options, None, [
            "--printshellcmds", "--config", f"sample_file={sheet}"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr[-2000:]}"
        merges, _, calls, matched = control_plan(result.stdout + result.stderr)
        wce = ["final__WT_ChIP_WCE_rep1__test_genome.bam",
               "final__WT_ChIP_WCE_rep2__test_genome.bam"]
        assert [k for k, v in merges.items() if v == wce] == [
            "merged__ChIP_broad__WT__WCE__test_genome.bam"]
        assert ("merged__ChIP_broad__WT__H3K9me2__test_genome.bam",
                "merged__ChIP_broad__WT__WCE__test_genome.bam") in calls
        assert matched["matchedctrl_pseudo1__ChIP_broad__WT__H3K9me2__test_genome.bam"][1] == \
            "merged__ChIP_broad__WT__WCE__test_genome.bam"
