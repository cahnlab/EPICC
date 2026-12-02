"""Per-sample rules on multi-genome sheets (issue #39 follow-ups).

Each test plans a dry-run over a copy of an assay's test sheet whose samples
are mapped to two references, then reads the planned jobs back: which rule
makes which file from which inputs, and the shell it would run.

  * map_only asks for the mapped_name checkpoints, and a dmC sample's stats;
  * RAMPAGE without a Control falls back to the RNA sample's mapped_name BAM;
  * sRNA structural-RNA depletion runs once per genome, and the size stats
    take the step reports as declared inputs;
  * the stats rules delete a shared download/trim log only for a sample with
    one genome;
  * the RNA dispatch declares the final BAM's index.
"""

import os
import re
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
        assert "map_sRNA__WT_sRNA_rep1.done" not in wanted
        # One alignment per (sample, genome), none under a bare name.
        mapped = {j["output"][0].split("/mapped/")[1].split("/")[0]
                  for j in _by_rule(jobs, "shortstack_map")}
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
        assert "map_mC__WT_leaf_WGBS_rep1.done" not in wanted
        assert not any(n.startswith("map_mC__") and "_dmC_" in n for n in wanted)
        assert _by_rule(jobs, "convert_bedmethyl_to_cx_report")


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
        assert "final__WT_RNA_rep1.bam" not in _names(tss["input"])


# ---------------------------------------------------------------------------
# sRNA structural-RNA depletion and size stats
# ---------------------------------------------------------------------------

class TestSrnaPerGenome:
    @pytest.fixture(scope="class")
    def jobs(self, repo_root, tmp_path_factory):
        tmp = tmp_path_factory.mktemp("srna")
        opts, res = _multi_genome_setup(tmp, "sRNA", nextflex_v3_deduplication=True)
        targets = [f"{res}/sRNA/reports/sizes_stats__WT_sRNA_rep1__{g}.txt"
                   for g in (G1, G2)]
        return _plan(repo_root, opts, *targets)

    def test_depletion_runs_once_per_genome(self, jobs):
        filt = _by_rule(jobs, "filter_structural_rna")
        assert {o for j in filt for o in _names(j["output"])
                if o.endswith(".fastq.gz")} == {
            f"filtered__WT_sRNA_rep1__{g}__R0.fastq.gz" for g in (G1, G2)}
        for j in filt:
            g = G2 if f"__{G2}__" in j["output"][0] else G1
            assert f"{g}_bt2_index" in " ".join(j["input"])
            # Its input is the shared, genome-free deduplicated read set.
            assert "deduplicated__WT_sRNA_rep1__R0.fastq.gz" in _names(j["input"])

    def test_dedup_is_shared_and_overwrites_its_report(self, jobs):
        (dedup,) = _by_rule(jobs, "deduplicate_srna_nextflexv3")
        assert "deduplicated_sizes_stats__WT_sRNA_rep1.txt" in _names(dedup["output"])
        assert "deduplicated_sizes_stats__WT_sRNA_rep1.txt\"" in dedup["shell"]
        assert ">> \"" not in dedup["shell"].split("uniq -c", 1)[1].split("\n", 1)[0]

    def test_shortstack_reads_the_genome_clean_fastq(self, jobs):
        for j in _by_rule(jobs, "shortstack_map"):
            g = G2 if f"__{G2}/" in j["output"][0] else G1
            assert f"clean__WT_sRNA_rep1__{g}.fastq.gz" in _names(j["input"])
            # ShortStack names its outputs after that FASTQ: no rename left.
            assert "mv " not in j["shell"]

    def test_size_stats_declare_the_step_reports(self, jobs):
        stats = _by_rule(jobs, "make_srna_size_stats")
        assert len(stats) == 2
        for j in stats:
            g = G2 if j["output"][0].endswith(f"__{G2}.txt") else G1
            inputs = _names(j["input"])
            assert "deduplicated_sizes_stats__WT_sRNA_rep1.txt" in inputs
            assert f"filtered_sizes_stats__WT_sRNA_rep1__{g}.txt" in inputs
            assert "-s " not in j["shell"]


# ---------------------------------------------------------------------------
# Stats logs and the RNA index
# ---------------------------------------------------------------------------

def _rm_line(shell):
    (line,) = [l for l in shell.splitlines() if l.strip().startswith("rm -f")]
    return line


class TestStatsLogs:
    def test_multi_genome_keeps_the_shared_logs(self, repo_root, tmp_path):
        opts, res = _multi_genome_setup(tmp_path, "RNA")
        targets = [f"{res}/RNA/reports/summary_RNA_PE_mapping_stats_WT_RNA_rep1__{g}.txt"
                   for g in (G1, G2)]
        jobs = _plan(repo_root, opts, *targets)
        stats = _by_rule(jobs, "make_rna_stats_pe")
        assert len(stats) == 2
        for j in stats:
            g = G2 if j["output"][0].endswith(f"__{G2}.txt") else G1
            # Both genomes' jobs read the shared logs ...
            assert "tmp__WT_RNA_rep1__downloading__PE.log" in _names(j["input"])
            rm = _rm_line(j["shell"])
            # ... so neither deletes them; each deletes its own.
            assert "tmp__WT_RNA_rep1__downloading__" not in rm
            assert "tmp__WT_RNA_rep1__trimming__" not in rm
            assert f"tmp__WT_RNA_rep1__{g}__mappingSTAR__PE.log" in rm

    def test_single_genome_still_cleans_up(self, repo_root, tmp_path):
        opts, res = _multi_genome_setup(
            tmp_path, "RNA", lambda rows: [r.replace(f"{G1},{G2}", G1) for r in rows])
        target = f"{res}/RNA/reports/summary_RNA_PE_mapping_stats_WT_RNA_rep1__{G1}.txt"
        (j,) = _by_rule(_plan(repo_root, opts, target), "make_rna_stats_pe")
        rm = _rm_line(j["shell"])
        assert "tmp__WT_RNA_rep1__downloading__PE.log" in rm
        assert f"tmp__WT_RNA_rep1__{G1}__mappingSTAR__PE.log" in rm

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


class TestRnaIndex:
    def test_dispatch_declares_the_bai(self, repo_root, tmp_path):
        opts, res = _multi_genome_setup(tmp_path, "RNA")
        target = f"{res}/RNA/mapped/final__WT_RNA_rep1__{G1}.bam.bai"
        (j,) = _by_rule(_plan(repo_root, opts, target), "pe_or_se_rna_dispatch")
        assert f"final__WT_RNA_rep1__{G1}.bam.bai" in _names(j["output"])
