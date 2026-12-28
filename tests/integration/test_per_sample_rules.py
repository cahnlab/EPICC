"""Per-sample rules on multi-genome sheets.

Each test plans a dry-run over a copy of an assay's test sheet whose samples
are mapped to two references, then reads the planned jobs back: which rule
makes which file from which inputs, and the shell it would run.

  * map_only asks for the mapped_name checkpoints, and a dmC sample's stats;
  * RAMPAGE without a Control falls back to the RNA sample's mapped_name BAM;
  * sRNA structural-RNA depletion runs once per genome, and the size stats
    take the step reports as declared inputs;
  * the stats rules read their logs from the sample cache and delete none;
  * the RNA dispatch declares the final BAM's index;
  * a replicate's peaks are called for its own layout.
"""

import os
import re
import shutil
import subprocess

import pytest
import yaml

from tests.integration.conftest import DATA_DIR

pytestmark = pytest.mark.integration

G1, G2 = "test_genome", "test_genome2"


def _multi_genome_setup(tmp_path, assay, sheet_edit=None, **options):
    """Options + sheet for `assay` with every row mapped to G1 and G2."""
    opts = yaml.safe_load((DATA_DIR / f"test_options_{assay}.yaml").read_text())
    opts["genomes"][G2] = dict(opts["genomes"][G1])
    lines = (DATA_DIR / f"test_samples_{assay}.tsv").read_text().splitlines()
    rows = [lines[0]] + [l.replace(f"\t{G1}\t", f"\t{G1},{G2}\t") for l in lines[1:]]
    if sheet_edit:
        rows = sheet_edit(rows)
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("\n".join(rows) + "\n")
    opts.update(
        sample_file=str(sheet),
        output_dir=str(tmp_path / "results"),
        genome_dir=str(tmp_path / "genomes"),
        sample_registration="off",
    )
    opts.update(options)
    options_file = tmp_path / "options.yaml"
    options_file.write_text(yaml.safe_dump(opts))
    return options_file, str(tmp_path / "results")


def _plan(repo_root, options_file, *targets):
    cmd = ["snakemake", "--dry-run", "--printshellcmds", "--nolock",
           "--configfile", str(options_file), "--cores", "1", "--", *targets]
    result = subprocess.run(cmd, cwd=str(repo_root), capture_output=True,
                            text=True, timeout=300)
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
    return _jobs(result.stdout)


_FIELD = re.compile(r"^    (input|output|log): (.*)$", re.M)


def _jobs(text):
    """Planned jobs as dicts: rule, input/output/log lists, shell text."""
    jobs = []
    for block in re.split(r"\n(?=(?:local)?rule \S+:\n)", text)[1:]:
        rule = re.match(r"(?:local)?rule (\S+):", block).group(1)
        job = {"rule": rule, "input": [], "output": [], "log": [], "shell": ""}
        for key, value in _FIELD.findall(block):
            job[key] = [v.strip() for v in value.split(",")]
        if "Shell command:" in block:
            job["shell"] = block.split("Shell command:", 1)[1]
        jobs.append(job)
    return jobs


def _by_rule(jobs, rule):
    return [j for j in jobs if j["rule"] == rule]


def _names(paths):
    return {os.path.basename(p) for p in paths}


@pytest.fixture(autouse=True)
def _need_snakemake(snakemake_available):
    if not snakemake_available:
        pytest.skip("Snakemake not installed")


# ---------------------------------------------------------------------------
# map_only
# ---------------------------------------------------------------------------

class TestMapOnly:
    def test_srna_requests_mapped_name_checkpoints(self, repo_root, tmp_path):
        opts, _ = _multi_genome_setup(tmp_path, "sRNA")
        jobs = _plan(repo_root, opts, "map_only")
        (target,) = _by_rule(jobs, "map_only")
        wanted = _names(target["input"])
        for g in (G1, G2):
            assert f"map_sRNA__WT_sRNA_rep1__{g}.done" in wanted
        # One alignment per (sample, genome), none under a bare name.
        mapped = {j["output"][0].split("/mapped/")[1].split("/")[0]
                  for j in _by_rule(jobs, "dispatch_srna_alignment")}
        assert mapped == {f"{s}__{g}" for s in (
            "WT_sRNA_rep1", "WT_sRNA_rep2", "mutant_sRNA_rep1",
            "mutant_sRNA_rep2", "mutant2_sRNA_rep1") for g in (G1, G2)}

    def test_mc_dmc_gets_a_stats_target(self, repo_root, tmp_path):
        opts, _ = _multi_genome_setup(tmp_path, "mC")
        jobs = _plan(repo_root, opts, "map_only")
        (target,) = _by_rule(jobs, "map_only")
        wanted = _names(target["input"])
        for g in (G1, G2):
            assert f"map_mC__WT_leaf_WGBS_rep1__{g}.done" in wanted
            # dmC has no map checkpoint; its per-sample end is the stats file
            # made from the converted CX report.
            assert f"summary_mC_SE_mapping_stats_WT_leaf_dmC_rep1__{g}.txt" in wanted
        assert not any(n.startswith("map_mC__") and "_dmC_" in n for n in wanted)
        assert _by_rule(jobs, "convert_dmc_cx")


# ---------------------------------------------------------------------------
# RAMPAGE TSS fallback
# ---------------------------------------------------------------------------

class TestRampageFallback:
    @staticmethod
    def _no_controls(rows):
        # One RNAseq replicate for WT, and RAMPAGE rows with no Control, so
        # assign_rna_input falls back to the RNA sample with the same levels.
        out = [rows[0]]
        for row in rows[1:]:
            cols = row.split("\t")
            if cols[0] == "RNAseq" and cols[2] == "genotype:WT" and cols[3] == "rep2":
                continue
            if cols[0] == "RAMPAGE":
                cols[7] = ""
            out.append("\t".join(cols))
        return out

    def test_fallback_uses_the_mapped_name_bam(self, repo_root, tmp_path):
        opts, res = _multi_genome_setup(tmp_path, "RNA", self._no_controls)
        target = f"{res}/RNA/TSS/TSS__final__WT_RAMPAGE_rep1__{G2}_peaks.narrowPeak"
        jobs = _plan(repo_root, opts, target)
        (tss,) = _by_rule(jobs, "call_rampage_TSS")
        assert f"final__WT_RNA_rep1__{G2}.bam" in _names(tss["input"])


# ---------------------------------------------------------------------------
# sRNA structural-RNA depletion and size stats
# ---------------------------------------------------------------------------

B32 = "[0-9a-z]{8}"


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not on PATH")
class TestSrnaPerGenome:
    @pytest.fixture(scope="class")
    @classmethod
    def jobs(cls, repo_root, tmp_path_factory):
        tmp = tmp_path_factory.mktemp("srna")
        opts, res = _multi_genome_setup(tmp, "sRNA", nextflex_v3_deduplication=True)
        targets = [f"{res}/sRNA/reports/sizes_stats__WT_sRNA_rep1__{g}.txt"
                   for g in (G1, G2)]
        return _plan(repo_root, opts, *targets)

    def test_depletion_runs_once_per_genome(self, jobs):
        filt = _by_rule(jobs, "deplete_structural_rnas")
        assert len(filt) == 2
        for j in filt:
            (reads,) = [o for o in j["output"] if o.endswith("/filtered.fastq.gz")]
            g = G2 if f"/{G2}/" in reads else G1
            assert re.search(rf"/sample_cache/s{B32}/t{B32}/{g}/d{B32}/filtered\.fastq\.gz$", reads)
            assert re.search(rf"/structural_RNAs/{g}/(fafile|rfam_[0-9.]+)/structural_rnas_bt2_index\b",
                             " ".join(j["input"]))
            # Its input is the shared, genome-free deduplicated read set.
            assert any(i.endswith("/nextflex/deduplicated.fastq.gz") for i in j["input"])

    def test_dedup_is_shared(self, jobs):
        (dedup,) = _by_rule(jobs, "deduplicate_srna")
        assert _names(dedup["output"]) == {"deduplicated.fastq.gz", "lengths.txt"}

    def test_shortstack_reads_the_genome_depleted_fastq(self, jobs):
        maps = _by_rule(jobs, "map_srna")
        assert len(maps) == 2
        for j in maps:
            g = G2 if f"/{G2}/" in j["output"][0] else G1
            (reads,) = [i for i in j["input"] if i.endswith(".fastq.gz")]
            assert re.search(rf"/{g}/d{B32}/filtered\.fastq\.gz$", reads)
            # The read file is linked under the UID, so no sample name
            # reaches the cache.
            assert "WT_sRNA" not in j["shell"]

    def test_size_stats_read_the_cached_length_tables(self, jobs):
        stats = _by_rule(jobs, "make_srna_size_stats")
        assert len(stats) == 2
        for j in stats:
            g = G2 if j["output"][0].endswith(f"__{G2}.txt") else G1
            tables = [i for i in j["input"] if i.endswith(".txt")]
            assert any(t.endswith("/trim_lengths.txt") for t in tables)
            assert any(t.endswith("/nextflex/lengths.txt") for t in tables)
            assert any(re.search(rf"/{g}/d{B32}/lengths\.txt$", t) for t in tables)


# ---------------------------------------------------------------------------
# Stats logs and the RNA index
# ---------------------------------------------------------------------------

class TestStatsLogs:
    def test_rna_stats_keep_the_cache_logs(self, repo_root, tmp_path):
        # RNA logs live in the sample cache too: each genome's stats job reads
        # the shared download and trim logs there, and deletes nothing.
        opts, res = _multi_genome_setup(tmp_path, "RNA")
        targets = [f"{res}/RNA/reports/summary_RNA_PE_mapping_stats_WT_RNA_rep1__{g}.txt"
                   for g in (G1, G2)]
        stats = _by_rule(_plan(repo_root, opts, *targets), "make_rna_stats_pe")
        assert len(stats) == 2
        fetch = {f for j in stats for f in j["input"] if f.endswith("/logs/fetch_pe.log")}
        assert len(fetch) == 1 and "/sample_cache/" in fetch.pop()
        for j in stats:
            assert not any(l.strip().startswith("rm -f") for l in j["shell"].splitlines())

    def test_chip_stats_keep_the_cache_logs(self, repo_root, tmp_path):
        # ChIP/ATAC logs live in the sample cache, where a renamed sample or
        # another genome reads them again, so the stats job deletes none.
        opts, _ = _multi_genome_setup(tmp_path, "ChIP")
        jobs = _plan(repo_root, opts, "map_only")
        stats = _by_rule(jobs, "make_mapping_stats_pe")
        assert stats, "no PE ChIP stats planned"
        for j in stats:
            assert any("/sample_cache/" in f for f in j["input"])
            assert not any(l.strip().startswith("rm -f") for l in j["shell"].splitlines())

    def test_map_only_makes_fastqc(self, repo_root, tmp_path):
        # FastQC always runs, while the temp reads exist: asked for later,
        # it would remake them and rerun the alignment.
        opts, _ = _multi_genome_setup(tmp_path, "ChIP")
        rules = {j["rule"] for j in _plan(repo_root, opts, "map_only")}
        assert {"fastqc_raw", "fastqc_trimmed"} <= rules


class TestMixedLayouts:
    def test_upset_takes_each_replicates_own_peaks(self, repo_root, tmp_path):
        """A paired-end replicate beside a single-end one: its peaks are called
        once, as paired-end, for the UpSet plot too."""
        def pair(rows):
            return [r.replace("tests/integration/data/mock_inputs/chip_narrow_wt_rep2_R0.fq.gz\tSE",
                              "SRR1\tPE") for r in rows]
        opts, res = _multi_genome_setup(tmp_path, "ChIP", pair, upset_allreps=True)
        jobs = _plan(repo_root, opts, f"{res}/combined/plots/Upset_combined_peaks__ChIP__test_ChIP__{G1}.pdf")
        calls = {n for j in jobs for n in _names(j["output"]) if n.startswith("peaks_")}
        assert f"peaks_se__final__WT_ChIP_H3K4me3_rep1__{G1}_peaks.narrowPeak" in calls
        assert f"peaks_pe__final__WT_ChIP_H3K4me3_rep2__{G1}_peaks.narrowPeak" in calls
        assert f"peaks_se__final__WT_ChIP_H3K4me3_rep2__{G1}_peaks.narrowPeak" not in calls


class TestRnaIndex:
    def test_dispatch_declares_the_bai(self, repo_root, tmp_path):
        opts, res = _multi_genome_setup(tmp_path, "RNA")
        target = f"{res}/RNA/mapped/final__WT_RNA_rep1__{G1}.bam.bai"
        (j,) = _by_rule(_plan(repo_root, opts, target), "dispatch_rna_alignment")
        assert f"final__WT_RNA_rep1__{G1}.bam.bai" in _names(j["output"])
