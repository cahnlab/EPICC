"""
Integration tests for RNA-seq and RAMPAGE workflows using Snakemake dry-run.

These tests verify that the Snakemake DAG can be correctly built and wildcards
resolved for RNAseq and RAMPAGE assay types without actually executing the rules.

Test samples (from test_samples_RNA.tsv):
  RNAseq:
    WT_RNA_rep1       RNAseq   PE   genotype:WT
    WT_RNA_rep2       RNAseq   PE   genotype:WT
    mutant_RNA_rep1   RNAseq   PE   genotype:mutant
    mutant_RNA_rep2   RNAseq   PE   genotype:mutant
  RAMPAGE:
    WT_RAMPAGE_rep1   RAMPAGE  PE   genotype:WT   (Control: WT_RNA_rep1)
    WT_RAMPAGE_rep2   RAMPAGE  PE   genotype:WT   (Control: WT_RNA_rep2)
"""

import os
import re
import subprocess

import pytest
from pathlib import Path

from tests.integration.conftest import (
    load_output_dir, run_snakemake_dryrun, run_snakemake_dag,
)
from workflow.scripts.sample_sheet import sample_set_digest


# Mark all tests in this module as integration tests
pytestmark = pytest.mark.integration

_OUTPUT_DIR = load_output_dir("test_options_RNA.yaml")


# ---------------------------------------------------------------------------
# Target path constants
# ---------------------------------------------------------------------------

# Per-replicate stranded bigwig targets (RNAseq = reverse stranded)
RNASEQ_WT_REP1_PLUS = f"{_OUTPUT_DIR}/RNA/tracks/WT_RNA_rep1__test_genome__plus.bw"
RNASEQ_WT_REP1_MINUS = f"{_OUTPUT_DIR}/RNA/tracks/WT_RNA_rep1__test_genome__minus.bw"

# Per-replicate stranded bigwig targets (RAMPAGE = forward stranded)
RAMPAGE_WT_REP1_PLUS = f"{_OUTPUT_DIR}/RNA/tracks/WT_RAMPAGE_rep1__test_genome__plus.bw"
RAMPAGE_WT_REP1_MINUS = f"{_OUTPUT_DIR}/RNA/tracks/WT_RAMPAGE_rep1__test_genome__minus.bw"

# Analysis-level names (Assay__levels_label__Genome)
RNASEQ_MUTANT_ANALYSIS = "RNAseq__mutant__test_genome"

# Analysis-level merged bigwig targets
RNASEQ_MUTANT_MERGED_PLUS = f"{_OUTPUT_DIR}/RNA/tracks/{RNASEQ_MUTANT_ANALYSIS}__plus.bw"
RNASEQ_MUTANT_MERGED_MINUS = f"{_OUTPUT_DIR}/RNA/tracks/{RNASEQ_MUTANT_ANALYSIS}__minus.bw"

# DEG targets
DEG_CHECKPOINT = f"{_OUTPUT_DIR}/RNA/chkpts/calling_DEGs__test_RNA__test_genome.done"
DEG_RPKM = f"{_OUTPUT_DIR}/RNA/DEG/genes_rpkm__test_RNA__test_genome.txt"
DEG_EXPRESSION_PLOT = f"{_OUTPUT_DIR}/RNA/plots/plot_expression__test_RNA__test_genome__unique_DEGs.pdf"

# RAMPAGE TSS targets
TSS_FINAL_REP1 = f"{_OUTPUT_DIR}/RNA/TSS/TSS__final__WT_RAMPAGE_rep1__test_genome_peaks.narrowPeak"
TSS_FINAL_REP2 = f"{_OUTPUT_DIR}/RNA/TSS/TSS__final__WT_RAMPAGE_rep2__test_genome_peaks.narrowPeak"


@pytest.fixture(scope="module")
def test_options(repo_root):
    """Get the path to the test options file."""
    config_path = repo_root / "tests" / "integration" / "data" / "test_options_RNA.yaml"
    assert config_path.exists(), f"Test options file not found at {config_path}"
    return str(config_path)


# ===========================================================================
# TestBasic
# ===========================================================================

class TestBasic:
    """Basic sanity checks for the RNA test configuration."""

    def test_snakemake_installed(self, snakemake_available):
        """Test that snakemake is available."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed or not in PATH")

    def test_options_file_exists(self, test_options):
        """Test that the test options file exists."""
        assert Path(test_options).exists()

    def test_sample_file_exists(self, repo_root):
        """Test that the test sample file exists."""
        sample_file = repo_root / "tests" / "integration" / "data" / "test_samples_RNA.tsv"
        assert sample_file.exists()


# ===========================================================================
# TestRNAseqWorkflow
# ===========================================================================

class TestRNAseqWorkflow:
    """Test RNAseq workflow dry-run."""

    def test_rnaseq_pe_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that dry-run succeeds for RNAseq PE stranded bigwig."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, RNASEQ_WT_REP1_PLUS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_rnaseq_pe_includes_star_rules(self, snakemake_available, repo_root, test_options):
        """RNA-seq aligns in the sample cache (align_rna), and a replicate's
        tracks are made there too and linked (link_track)."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, RNASEQ_WT_REP1_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        for rule in ("fetch_reads_pe", "trim_reads_pe", "align_rna", "link_track"):
            assert rule in output, f"RNAseq PE should use {rule}"
        assert "/sample_cache/" in output

    def test_rnaseq_pe_includes_stranded_bigwig_rule(self, snakemake_available, repo_root, test_options):
        """A replicate's stranded tracks are made in the cache (track_rna_stranded)."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, RNASEQ_WT_REP1_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "track_rna_stranded" in output, "RNAseq should use the track_rna_stranded rule"


# ===========================================================================
# TestStrandedBigwigs
# ===========================================================================

class TestStrandedBigwigs:
    """Test that stranded bigwig targets resolve for both plus and minus strands."""

    def test_plus_strand_resolves(self, snakemake_available, repo_root, test_options):
        """Test that plus-strand bigwig resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, RNASEQ_WT_REP1_PLUS)
        assert result.returncode == 0, f"Plus strand failed: {result.stderr}"

    def test_minus_strand_resolves(self, snakemake_available, repo_root, test_options):
        """Test that minus-strand bigwig resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, RNASEQ_WT_REP1_MINUS)
        assert result.returncode == 0, f"Minus strand failed: {result.stderr}"

    def test_rampage_stranded_bigwigs_resolve(self, snakemake_available, repo_root, test_options):
        """Test that RAMPAGE stranded bigwigs resolve."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        for target in (RAMPAGE_WT_REP1_PLUS, RAMPAGE_WT_REP1_MINUS):
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"RAMPAGE strand target failed for {target}: {result.stderr}"


# ===========================================================================
# TestReplicateMerging
# ===========================================================================

class TestReplicateMerging:
    """Test replicate merging rules for RNAseq with multiple replicates."""

    def test_rnaseq_two_reps_trigger_merging(self, snakemake_available, repo_root, test_options):
        """RNAseq mutant has 2 reps -- merged replicate rules should appear."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, RNASEQ_MUTANT_MERGED_PLUS, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        output = result.stdout + result.stderr
        assert "merging_rna_replicates" in output, \
            "RNAseq with 2 reps should trigger merging_rna_replicates rule"

    def test_merged_bigwig_resolves(self, snakemake_available, repo_root, test_options):
        """Test that merged analysis-level bigwig target resolves."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        for target in (RNASEQ_MUTANT_MERGED_PLUS, RNASEQ_MUTANT_MERGED_MINUS):
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Merged bigwig failed for {target}: {result.stderr}"


# ===========================================================================
# TestDEGAnalysis
# ===========================================================================

class TestDEGAnalysis:
    """Test DEG (differential expression) analysis dry-run."""

    def test_deg_checkpoint_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that DEG calling dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, DEG_CHECKPOINT)
        assert result.returncode == 0, f"DEG dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_deg_includes_r_script(self, snakemake_available, repo_root, test_options):
        """Test that DEG workflow includes the R_call_DEGs.R script."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, DEG_CHECKPOINT, ["--printshellcmds"])
        assert result.returncode == 0, f"DEG dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "R_call_DEGs.R" in output, "DEG workflow should include R_call_DEGs.R"

    def test_rpkm_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that RPKM gathering dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, DEG_RPKM)
        assert result.returncode == 0, f"RPKM dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_expression_plot_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that expression plot dry-run succeeds."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, DEG_EXPRESSION_PLOT)
        assert result.returncode == 0, f"Expression plot dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


# ===========================================================================
# TestRAMPAGEWorkflow
# ===========================================================================

class TestRAMPAGEWorkflow:
    """Test RAMPAGE TSS calling workflow dry-run."""

    def test_rampage_tss_dryrun_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that RAMPAGE TSS dry-run succeeds for a per-replicate target."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, TSS_FINAL_REP1)
        assert result.returncode == 0, f"TSS dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_rampage_uses_rnaseq_control(self, snakemake_available, repo_root, test_options):
        """Test that RAMPAGE TSS calling uses RNAseq as control input."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, TSS_FINAL_REP1, ["--printshellcmds"])
        assert result.returncode == 0, f"TSS dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "call_rampage_TSS" in output, "RAMPAGE workflow should include call_rampage_TSS rule"
        # The control BAM should reference the RNAseq sample
        assert "WT_RNA_rep1" in output, "RAMPAGE TSS should use WT_RNA_rep1 as control"

    def test_rampage_tss_rep2_resolves(self, snakemake_available, repo_root, test_options):
        """Test that RAMPAGE TSS resolves for rep2."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, TSS_FINAL_REP2)
        assert result.returncode == 0, f"TSS rep2 dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_rampage_includes_macs2(self, snakemake_available, repo_root, test_options):
        """Test that RAMPAGE TSS calling uses macs2."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, TSS_FINAL_REP1, ["--printshellcmds"])
        assert result.returncode == 0, f"TSS dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "macs2" in output, "RAMPAGE TSS calling should use macs2"

    def test_controls_of_other_levels(self, snakemake_available, repo_root, test_options, tmp_path):
        """The Control column names the RNA-seq sample, whatever its Levels; a
        sample without any is left out of the TSS calls and their UpSet plot."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        sheet = (repo_root / "tests/integration/data/test_samples_RNA.tsv").read_text()
        rows = [line.split("\t") for line in sheet.splitlines()]
        rampage = [r for r in rows if r[0] == "RAMPAGE"]
        for r in rampage:
            r[7] = r[7].replace("WT_RNA", "mutant_RNA")
        rows += [["RAMPAGE", "test_genome", f"genotype:{g}", "rep1", f"SRR{i}", "PE", "", c, ""]
                 for i, (g, c) in enumerate([("other", "WT_RNA_rep1"), ("alone", "")], 1)]
        path = tmp_path / "samples.tsv"
        path.write_text("\n".join("\t".join(r) for r in rows) + "\n")
        result = run_snakemake_dryrun(
            repo_root, test_options, f"{_OUTPUT_DIR}/combined/plots/Upset_combined_TSS__RAMPAGE__test_RNA__test_genome.pdf",
            ["--printshellcmds", "--config", f"sample_file={path}"])
        assert result.returncode == 0, result.stdout + result.stderr
        calls = {m[1]: m[0] for m in re.findall(r"callpeak -t \S+ -c (.*?) -f BAM.*?-n TSS__merged__(\S+)", result.stdout)}
        calls = {name: [os.path.basename(f) for f in files.split()] for name, files in calls.items()}
        assert calls == {"RAMPAGE__WT__test_genome": ["merged__RNAseq__mutant__test_genome.bam"],
                         "RAMPAGE__other__test_genome": ["final__WT_RNA_rep1__test_genome.bam"]}


# ===========================================================================
# TestWildcardResolution
# ===========================================================================

class TestWildcardResolution:
    """Test wildcard resolution for all RNA sample types."""

    def test_rnaseq_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for all RNAseq samples."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            f"{_OUTPUT_DIR}/RNA/tracks/WT_RNA_rep1__test_genome__plus.bw",
            f"{_OUTPUT_DIR}/RNA/tracks/WT_RNA_rep2__test_genome__minus.bw",
            f"{_OUTPUT_DIR}/RNA/tracks/mutant_RNA_rep1__test_genome__plus.bw",
            f"{_OUTPUT_DIR}/RNA/tracks/mutant_RNA_rep2__test_genome__minus.bw",
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"

    def test_rampage_wildcards_resolve(self, snakemake_available, repo_root, test_options):
        """Test that wildcards resolve for RAMPAGE samples."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        targets = [
            f"{_OUTPUT_DIR}/RNA/tracks/WT_RAMPAGE_rep1__test_genome__plus.bw",
            f"{_OUTPUT_DIR}/RNA/tracks/WT_RAMPAGE_rep2__test_genome__minus.bw",
        ]
        for target in targets:
            result = run_snakemake_dryrun(repo_root, test_options, target)
            assert result.returncode == 0, f"Wildcard resolution failed for {target}: {result.stderr}"


# ===========================================================================
# TestDAGStructure
# ===========================================================================

class TestDAGStructure:
    """Test DAG generation and structure for RNA workflows."""

    def test_dag_generation_succeeds(self, snakemake_available, repo_root, test_options):
        """Test that DAG can be generated."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, RNASEQ_WT_REP1_PLUS)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        assert len(result.stdout) > 0, "DAG output is empty"

    def test_dag_contains_star_rules(self, snakemake_available, repo_root, test_options):
        """Test that DAG for an RNAseq target contains STAR-specific rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, RNASEQ_WT_REP1_PLUS)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        dag_output = result.stdout
        for rule in ("make_STAR_indices", "align_rna", "track_rna_stranded"):
            assert rule in dag_output, f"Rule '{rule}' not found in RNA DAG"

    def test_dag_contains_tss_rules(self, snakemake_available, repo_root, test_options):
        """Test that DAG for a RAMPAGE TSS target contains TSS-specific rules."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, TSS_FINAL_REP1)
        assert result.returncode == 0, f"DAG generation failed: {result.stderr}"
        dag_output = result.stdout
        assert "call_rampage_TSS" in dag_output, "Rule 'call_rampage_TSS' not found in RAMPAGE DAG"

    def test_dag_rule_dependencies(self, snakemake_available, repo_root, test_options):
        """Test that DAG shows correct rule dependencies."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dag(repo_root, test_options, RNASEQ_WT_REP1_PLUS)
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
        target = f"{_OUTPUT_DIR}/RNA/tracks/nonexistent_sample__plus.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode != 0, "Should fail for non-existent sample"

    def test_invalid_strand_suffix(self, snakemake_available, repo_root, test_options):
        """Test that invalid strand suffix fails."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        target = f"{_OUTPUT_DIR}/RNA/tracks/WT_RNA_rep1__INVALID.bw"
        result = run_snakemake_dryrun(repo_root, test_options, target)
        assert result.returncode != 0, "Should fail for invalid strand suffix"


# ===========================================================================
# TestNoReplicates
# ===========================================================================

@pytest.mark.parametrize("env,edger,instead,skipped", [
    ("RNA", "call_all_DEGs", "gather_gene_expression_rpkm", "the differentially expressed genes"),
    ("sRNA", "call_all_differential_srna_clusters", "collect_srna_target_results", "the differential sRNA clusters")])
class TestNoReplicates:
    """Without a replicate edgeR can't compare samples: a run plans the rest,
    and says so. One replicate of one sample is enough."""

    def _plan(self, repo_root, tmp_path, env, keep):
        data = repo_root / "tests" / "integration" / "data"
        header, *rows = (data / f"test_samples_{env}.tsv").read_text().splitlines()
        sheet = tmp_path / "samples.tsv"
        sheet.write_text("\n".join([header, *(r for r in rows if keep(r.split("\t")))]) + "\n")
        result = run_snakemake_dryrun(repo_root, str(data / f"test_options_{env}.yaml"), None,
                                      ["--config", f"sample_file={sheet}"])
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout + result.stderr

    def test_no_replicate(self, snakemake_available, repo_root, tmp_path, env, edger, instead, skipped):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        said = self._plan(repo_root, tmp_path, env, lambda r: r[3] == "rep1" and r[0] != "RAMPAGE")
        assert edger not in said and "unique_DEGs" not in said and instead in said
        assert len(re.findall("WARNING: no (RNAseq|sRNA) sample on test_genome has a replicate", said)) == 1
        assert skipped in said

    def test_a_replicate_of_one_sample(self, snakemake_available, repo_root, tmp_path, env, edger, instead, skipped):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        said = self._plan(repo_root, tmp_path, env, lambda r: r[3] == "rep1" or r[2] == "genotype:WT")
        assert edger in said and instead in said and "has a replicate" not in said

    def test_one_sample(self, snakemake_available, repo_root, tmp_path, env, edger, instead, skipped):
        """Nothing to compare, so nothing to say."""
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        said = self._plan(repo_root, tmp_path, env, lambda r: r[2] == "genotype:WT" and r[3] == "rep1" and r[0] != "RAMPAGE")
        assert edger not in said and instead in said and "has a replicate" not in said


@pytest.mark.parametrize("env,kept", [("RNA", False), ("sRNA", False), ("RNA", True), ("sRNA", True)])
def test_an_earlier_comparison_goes_with_the_replicates(snakemake_available, repo_root, tmp_path, env, kept):
    """The step that gathers the counts, which every run with other libraries
    has, removes the comparison of an earlier run when there is no replicate
    left (run for real, on counts made here), and only then."""
    if not snakemake_available:
        pytest.skip("Snakemake not installed")
    data, out = repo_root / "tests" / "integration" / "data", tmp_path / "results"
    header, *rows = (data / f"test_samples_{env}.tsv").read_text().splitlines()
    rows = [r for r in rows if r.split("\t")[0] != "RAMPAGE" and (kept or r.split("\t")[3] == "rep1")]
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("\n".join([header, *rows]) + "\n")
    names = [f"{level.split(':')[1]}_{env}_{rep}__test_genome" for _, _, level, rep, *_ in (r.split("\t") for r in rows)]
    name = f"test_{env}__test_genome"
    if env == "RNA":
        rule, made = "prep_files_for_DEGs", f"RNA/DEG/samples__{name}.txt"
        inputs = {f"RNA/DEG/counts__{n}.tab": "g1\t5\t5\t5\tI\t0\t9\t+\t9\n" for n in names}
        old = [f"RNA/DEG/DEG_{name}__WT_vs_mutant.txt", f"RNA/GO/topGO__{name}__UP_in_WT__BP_GOs.txt"]
    else:
        rule, folder = "collect_srna_target_results", f"sRNA/clusters/{name}__on_new_clusters"
        made = f"{folder}/Counts.txt"
        shared = f"sRNA/shortstack/test_genome__on_new_clusters__{sample_set_digest(names)}"
        inputs = {f"{shared}/{f}.txt": f"{f}\n" for f in ("Counts", "Results")}
        old = [f"{folder}/DEG_WT_vs_mutant.txt", f"sRNA/plots/Volcano__{name}__on_new_clusters__WT_vs_mutant.pdf"]
    for file, text in [*inputs.items(), *((f, "old") for f in old)]:
        (out / file).parent.mkdir(parents=True, exist_ok=True)
        (out / file).write_text(text)
    run = subprocess.run(
        ["snakemake", "--snakefile", str(repo_root / "workflow" / "Snakefile"), "--nolock", "--cores", "1",
         "--configfile", str(data / f"test_options_{env}.yaml"), "--allowed-rules", rule,
         "--config", f"output_dir={out}", f"genome_dir={tmp_path}/genomes", "sample_registration=off",
         f"sample_file={sheet}", "--", str(out / made)], cwd=repo_root, capture_output=True, text=True, timeout=300)
    assert run.returncode == 0, run.stderr[-3000:]
    assert (out / made).exists()
    if env == "sRNA":
        assert [(out / folder / f"{f}.txt").read_text() for f in ("Counts", "Results")] == ["Counts\n", "Results\n"]
    assert [(out / f).exists() for f in old] == [kept, kept]
