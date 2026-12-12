"""
Integration tests for CUT&RUN / CUT&Tag workflows using Snakemake dry-run.

Verifies that the DAG resolves for all four CUT&x assay variants and
that the per-assay-family default peak callers (epic2 for *_broad,
SEACR for *_narrow) are reachable. Also exercises the CLI override path
that swaps the default for MACS2.

Test samples (from test_samples_CUT.tsv):
  CUT_RUN_broad  (H3K27me3 PE)  WT × 2 reps + IgG (shared Control)
  CUT_RUN_narrow (TF1 PE)       WT × 2 reps      (shared CR IgG)
  CUT_TAG_broad  (H3K27me3 SE)  WT × 2 reps + IgG (shared Control)
  CUT_TAG_narrow (TF1 SE)       WT × 2 reps      (shared CT IgG)
"""

import re
import pytest
from pathlib import Path

from tests.integration.conftest import (
    control_plan,
    load_output_dir, run_snakemake_dryrun,
)


pytestmark = pytest.mark.integration

_OUTPUT_DIR = load_output_dir("test_options_CUT.yaml")


# ---------------------------------------------------------------------------
# Per-replicate peak targets (one per assay-variant × layout)
# ---------------------------------------------------------------------------
# Post-alignment paths carry the genome (mapped_name), so these must be
# qualified — a bare name is still constructible via wildcards but is not what
# the pipeline actually builds, which is how a peak-type regression once slipped
# past these tests.
_G = "test_genome"
CR_BROAD_PE_PEAKS  = f"{_OUTPUT_DIR}/ChIP/peaks/peaks_pe__final__WT_CR_H3K27me3_rep1__{_G}_peaks.broadPeak"
CR_NARROW_PE_PEAKS = f"{_OUTPUT_DIR}/ChIP/peaks/peaks_pe__final__WT_CR_TF1_rep1__{_G}_peaks.narrowPeak"
CT_BROAD_SE_PEAKS  = f"{_OUTPUT_DIR}/ChIP/peaks/peaks_se__final__WT_CT_H3K27me3_rep1__{_G}_peaks.broadPeak"
CT_NARROW_SE_PEAKS = f"{_OUTPUT_DIR}/ChIP/peaks/peaks_se__final__WT_CT_TF1_rep1__{_G}_peaks.narrowPeak"

# Analysis-level (merged) peak targets — exercise replicate merging
CR_BROAD_ANALYSIS  = "CUT_RUN_broad__WT__H3K27me3__test_genome"
CR_NARROW_ANALYSIS = "CUT_RUN_narrow__WT__TF1__test_genome"
CT_BROAD_ANALYSIS  = "CUT_TAG_broad__WT__H3K27me3__test_genome"
CT_NARROW_ANALYSIS = "CUT_TAG_narrow__WT__TF1__test_genome"

CR_BROAD_SELECTED  = f"{_OUTPUT_DIR}/ChIP/peaks/selected_peaks__{CR_BROAD_ANALYSIS}.bedPeak"
CR_NARROW_SELECTED = f"{_OUTPUT_DIR}/ChIP/peaks/selected_peaks__{CR_NARROW_ANALYSIS}.bedPeak"
CT_BROAD_SELECTED  = f"{_OUTPUT_DIR}/ChIP/peaks/selected_peaks__{CT_BROAD_ANALYSIS}.bedPeak"
CT_NARROW_SELECTED = f"{_OUTPUT_DIR}/ChIP/peaks/selected_peaks__{CT_NARROW_ANALYSIS}.bedPeak"


@pytest.fixture(scope="module")
def test_options(repo_root):
    config_path = repo_root / "tests" / "integration" / "data" / "test_options_CUT.yaml"
    assert config_path.exists(), f"Test options file not found at {config_path}"
    return str(config_path)


# ===========================================================================
# Basic
# ===========================================================================

class TestBasic:

    def test_snakemake_installed(self, snakemake_available):
        if not snakemake_available:
            pytest.skip("Snakemake not installed or not in PATH")

    def test_options_file_exists(self, test_options):
        assert Path(test_options).exists()

    def test_sample_file_exists(self, repo_root):
        sample_file = repo_root / "tests" / "integration" / "data" / "test_samples_CUT.tsv"
        assert sample_file.exists()


# ===========================================================================
# CUT&RUN broad / narrow (PE)
# ===========================================================================

class TestCUTRUN:
    """CUT&RUN workflow dry-run (PE: paired-end fragments → bedgraph for SEACR;
    epic2 reads BAM directly for broad)."""

    def test_cr_broad_pe_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CR_BROAD_PE_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_cr_broad_uses_calling_peaks_pe(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, CR_BROAD_PE_PEAKS, ["--printshellcmds"]
        )
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "calling_peaks_pe" in output, \
            "CUT_RUN_broad PE should dispatch through calling_peaks_pe rule"

    def test_cr_broad_default_caller_is_epic2(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, CR_BROAD_PE_PEAKS, ["--printshellcmds"]
        )
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        # The dispatcher emits 'caller=epic2' in its banner via printf
        assert "caller=epic2" in output or "epic2" in output, \
            "CUT_RUN_broad default caller should be epic2"

    def test_cr_narrow_pe_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CR_NARROW_PE_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_cr_narrow_default_caller_is_seacr(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, CR_NARROW_PE_PEAKS, ["--printshellcmds"]
        )
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "SEACR" in output or "seacr" in output, \
            "CUT_RUN_narrow default caller should be SEACR"


# ===========================================================================
# CUT&Tag broad / narrow (SE)
# ===========================================================================

class TestCUTTag:
    """CUT&Tag SE: SEACR uses direct genomecov; epic2 reads BAM directly."""

    def test_ct_broad_se_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CT_BROAD_SE_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_ct_broad_uses_calling_peaks_se(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, CT_BROAD_SE_PEAKS, ["--printshellcmds"]
        )
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        output = result.stdout + result.stderr
        assert "calling_peaks_se" in output, \
            "CUT_TAG_broad SE should dispatch through calling_peaks_se rule"

    def test_ct_narrow_se_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CT_NARROW_SE_PEAKS)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


# ===========================================================================
# Replicate merging — CUT&x with 2 reps must reach pseudoreps + selected_peaks
# ===========================================================================

class TestReplicateMerging:

    def test_cr_broad_selected_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CR_BROAD_SELECTED)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_cr_narrow_selected_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CR_NARROW_SELECTED)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_ct_broad_selected_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CT_BROAD_SELECTED)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"

    def test_ct_narrow_selected_peaks_dryrun(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, CT_NARROW_SELECTED)
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"


# ===========================================================================
# Caller override — switch to MACS2 via --config
# ===========================================================================

class TestCallerOverride:
    """A user can swap the default caller per family via cut_callpeaks.{broad,narrow}_caller.

    These tests pass --config overrides to verify the override is honored
    without rewriting the options file."""

    def test_cr_broad_can_use_macs2(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, CR_BROAD_PE_PEAKS,
            ["--config", "cut_callpeaks={'broad_caller':'macs2','narrow_caller':'seacr'}",
             "--printshellcmds"],
        )
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        output = result.stdout + result.stderr
        assert "caller=macs2" in output or "macs2 callpeak" in output, \
            "CUT_RUN_broad with broad_caller=macs2 override should use MACS2"

    def test_cr_narrow_can_use_macs2(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(
            repo_root, test_options, CR_NARROW_PE_PEAKS,
            ["--config", "cut_callpeaks={'broad_caller':'epic2','narrow_caller':'macs2'}",
             "--printshellcmds"],
        )
        assert result.returncode == 0, f"Dry-run failed:\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        output = result.stdout + result.stderr
        assert "caller=macs2" in output or "macs2 callpeak" in output, \
            "CUT_RUN_narrow with narrow_caller=macs2 override should use MACS2"


# ===========================================================================
# Each peak-calling job carries only its own caller's settings
# ===========================================================================

class TestCallerArgs:
    """calling_peaks_pe/_se serve MACS2, epic2 and SEACR. A job's params hold
    only its own caller's settings (peak_caller_args), so changing, say,
    seacr_norm reruns the SEACR jobs and not every peak call."""

    _JOB = re.compile(
        r"Calling (?:broad|narrow) peaks \(caller=(?P<caller>\w+)\) "
        r"for (?:paired|single)-end (?P<name>\S+).*?"
        r'read -r seacr_norm seacr_threshold <<< "(?P<args>[^"]*)"', re.S)

    def _jobs(self, repo_root, test_options, extra=()):
        result = run_snakemake_dryrun(repo_root, test_options, None,
                                      ["--printshellcmds", *extra])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        jobs = {m.group("name"): (m.group("caller"), m.group("args"))
                for m in self._JOB.finditer(result.stdout + result.stderr)}
        assert jobs, "no peak-calling jobs in the dry-run output"
        return jobs

    # The fixture leaves seacr_norm out, so SEACR gets the shipped default
    # unless the run overrides it.
    @pytest.mark.parametrize("extra, seacr", [
        ((), "norm stringent"),
        (("--config", "cut_callpeaks={'seacr_norm':'non'}"), "non stringent"),
    ], ids=["shipped_default", "seacr_norm_non"])
    def test_epic2_and_seacr_get_their_own_settings(self, snakemake_available, repo_root,
                                                    test_options, extra, seacr):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        want = {"seacr": seacr, "epic2": "--bin-size 150 --gaps-allowed 2"}
        jobs = self._jobs(repo_root, test_options, extra)
        assert {c for c, _ in jobs.values()} == set(want)
        for name, (caller, args) in jobs.items():
            assert args == want[caller], f"{name} ({caller}) got {args!r}"

    def test_macs2_gets_the_layouts_options(self, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        # seacr_norm is changed too: it must not reach the MACS2 jobs.
        jobs = self._jobs(repo_root, test_options, [
            "--config", "cut_callpeaks={'broad_caller':'macs2','narrow_caller':'macs2',"
            "'seacr_norm':'non'}"])
        assert {c for c, _ in jobs.values()} == {"macs2"}
        pe = "--keep-dup all --nomodel"
        se = "--keep-dup all --nomodel --shift -75 --extsize 150"
        for name, (_, args) in jobs.items():
            # CR samples are paired-end, CT samples single-end.
            assert args == (pe if "_CR_" in name or name.startswith("CUT_RUN") else se), name


# ===========================================================================
# Per-replicate peak calling must agree with its analysis group
# ===========================================================================

class TestPerReplicatePeakTypeMatchesAnalysis:
    """A replicate and its merged group must use the same peak type and caller.

    They are resolved by different paths — the replicate through a
    genome-qualified mapped_name, the group through its analysis name — so they
    can disagree. When they did, replicates were called broad/macs2 while the
    output kept the narrow name from the target generator.
    """

    _BANNER = re.compile(
        r"Calling (?P<peaktype>broad|narrow) peaks \(caller=(?P<caller>\w+)\) "
        r"for (?:paired|single)-end (?P<name>\S+)"
    )

    @pytest.fixture(scope="class")
    @classmethod
    def banners(cls, snakemake_available, repo_root, test_options):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        result = run_snakemake_dryrun(repo_root, test_options, None, ["--printshellcmds"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
        out = result.stdout + result.stderr
        found = {}
        for m in cls._BANNER.finditer(out):
            found[m.group("name")] = (m.group("peaktype"), m.group("caller"))
        assert found, "no peak-calling banners in the dry-run output"
        return found

    @pytest.mark.parametrize("analysis,replicates", [
        (CR_BROAD_ANALYSIS,  ["WT_CR_H3K27me3_rep1", "WT_CR_H3K27me3_rep2"]),
        (CR_NARROW_ANALYSIS, ["WT_CR_TF1_rep1", "WT_CR_TF1_rep2"]),
        (CT_BROAD_ANALYSIS,  ["WT_CT_H3K27me3_rep1", "WT_CT_H3K27me3_rep2"]),
        (CT_NARROW_ANALYSIS, ["WT_CT_TF1_rep1", "WT_CT_TF1_rep2"]),
    ])
    def test_replicates_match_their_group(self, banners, analysis, replicates):
        assert analysis in banners, f"no peak call planned for {analysis}"
        expected = banners[analysis]
        for rep in replicates:
            key = f"{rep}__test_genome"
            assert key in banners, f"no peak call planned for replicate {key}"
            assert banners[key] == expected, (
                f"{key} called as {banners[key]} but its group {analysis} "
                f"is {expected}"
            )

    def test_narrow_cut_replicates_do_not_fall_back_to_macs2(self, banners):
        """The specific regression: narrow CUT replicates using macs2/broad."""
        for rep in ("WT_CR_TF1_rep1__test_genome", "WT_CT_TF1_rep1__test_genome"):
            peaktype, caller = banners[rep]
            assert (peaktype, caller) == ("narrow", "seacr"), \
                f"{rep} should be narrow/seacr, got {peaktype}/{caller}"

    def test_mismatched_peak_type_request_is_rejected(
            self, snakemake_available, repo_root, test_options):
        """A contradictory request must fail rather than be quietly honoured.

        The peak type in the filename is what the shell uses, so asking for a
        broadPeak path for a narrow sample would otherwise broad-call it.
        """
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        wrong = CR_NARROW_PE_PEAKS.replace("narrowPeak", "broadPeak")
        result = run_snakemake_dryrun(repo_root, test_options, wrong)
        assert result.returncode != 0, \
            "requesting a broadPeak path for a narrow sample should fail"
        assert "Peak type mismatch" in (result.stdout + result.stderr)


@pytest.fixture(scope="module")
def plan(snakemake_available, repo_root, test_options):
    """control_plan of a full dry-run with the shell commands printed."""
    if not snakemake_available:
        pytest.skip("Snakemake not installed")
    result = run_snakemake_dryrun(repo_root, test_options, None, ["--printshellcmds"])
    assert result.returncode == 0, f"Dry-run failed: {result.stderr}"
    return control_plan(result.stdout + result.stderr)


class TestCutControlsStayApart:
    """A CUT&RUN IgG and a CUT&Tag IgG of the same Levels are two experiments:
    each merged CUT&x call, and its pseudo-replicates, use its own assay's
    IgG (build_control_merge_key keeps the assay). In the fixture each IgG
    has one replicate, used as it is; with two replicates per assay, each
    assay's IgG is merged on its own."""

    G = "test_genome"

    def test_one_replicate_iggs_are_not_merged(self, plan):
        # Each assay's IgG has one replicate: its final BAM is the control.
        merges = plan[0]
        assert not [k for k in merges if "IgG" in k]

    @pytest.mark.parametrize("file_type", ["merged", "pseudo1", "pseudo2"])
    @pytest.mark.parametrize("assay", ["CUT_RUN", "CUT_TAG"])
    def test_merged_calls_use_their_assays_control(self, plan, assay, file_type):
        _, _, calls, matched = plan
        ip = f"{file_type}__{assay}_broad__WT__H3K27me3__{self.G}.bam"
        tag = {"CUT_RUN": "CR", "CUT_TAG": "CT"}[assay]
        merged_ctrl = f"final__WT_{tag}_IgG_rep1__{self.G}.bam"
        if file_type == "merged":
            assert (ip, merged_ctrl) in calls
        else:
            # pseudorep_control: matched (default), sampled from the merged IgG
            ctrl = f"matchedctrl_{file_type}__{assay}_broad__WT__H3K27me3__{self.G}.bam"
            assert (ip, ctrl) in calls
            assert matched[ctrl] == (ip, merged_ctrl)


class TestCutIggsOfTwoReplicates:
    """Two IgG replicates per assay, each IP replicate naming its own: each
    assay's IgG replicates merge together, never with the other assay's."""

    def test_each_assay_merges_its_own_iggs(self, snakemake_available, repo_root,
                                            test_options, tmp_path):
        if not snakemake_available:
            pytest.skip("Snakemake not installed")
        src = repo_root / "tests" / "integration" / "data" / "test_samples_CUT.tsv"
        lines = src.read_text().splitlines()
        out = []
        for line in lines:
            f = line.split("\t")
            if len(f) > 7 and f[6] == "IgG":
                out.append(line)
                f[3] = "rep2"
                # a second IgG replicate, with read files of its own (empty
                # stubs: a dry-run reads none)
                files = []
                for path in f[4].split(","):
                    stub = tmp_path / ("rep2_" + Path(path).name)
                    stub.touch()
                    files.append(str(stub))
                f[4] = ",".join(files)
                out.append("\t".join(f))
                continue
            if len(f) > 7 and f[3] == "rep2" and f[7].endswith("_IgG_rep1"):
                f[7] = f[7][:-len("rep1")] + "rep2"
                line = "\t".join(f)
            out.append(line)
        sheet = tmp_path / "two_iggs.tsv"
        sheet.write_text("\n".join(out) + "\n")
        result = run_snakemake_dryrun(repo_root, test_options, None, [
            "--printshellcmds", "--config", f"sample_file={sheet}"])
        assert result.returncode == 0, f"Dry-run failed: {result.stderr[-2000:]}"
        merges, _, calls, _ = control_plan(result.stdout + result.stderr)
        g = "test_genome"
        for assay, tag in (("CUT_RUN", "CR"), ("CUT_TAG", "CT")):
            group = f"merged__{assay}__WT__IgG__{g}.bam"
            assert merges[group] == [f"final__WT_{tag}_IgG_rep1__{g}.bam",
                                     f"final__WT_{tag}_IgG_rep2__{g}.bam"]
            assert (f"merged__{assay}_broad__WT__H3K27me3__{g}.bam", group) in calls
