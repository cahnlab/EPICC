"""DEG settings: deg_options / srna_deg_options resolution, the epicc flags,
how the rules pass them on, and the edgeR helpers (deg_common.R) where R
with edgeR is available."""

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

from deg_inputs import clear_comparison, comparable  # noqa: E402
from deg_options import DEG_DEFAULTS, SRNA_DEFAULTS, deg_args, deg_settings  # noqa: E402


class TestSettings:
    def test_defaults(self):
        assert deg_settings({}) == {"test": "qlf", "fdr": 0.05, "min_log2fc": 1.0,
                                    "prior_count": 2.0}
        assert deg_settings({}, "sRNA") == {**deg_settings({}), "normalization": "tmm"}

    def test_shipped_options_are_the_defaults(self):
        cfg = yaml.safe_load((REPO / "config" / "epicc-options.yaml").read_text())
        assert deg_settings(cfg) == deg_settings({}, "RNA")
        assert deg_settings(cfg, "sRNA") == deg_settings({}, "sRNA")
        assert set(cfg["deg_options"]) == set(DEG_DEFAULTS)
        assert cfg["srna_deg_options"] == SRNA_DEFAULTS

    def test_srna_follows_rna(self):
        cfg = {"deg_options": {"test": "treat", "min_log2fc": 0.5}}
        assert deg_settings(cfg, "sRNA") == {**deg_settings(cfg, "RNA"), "normalization": "tmm"}

    def test_srna_overrides_key_by_key(self):
        cfg = {"deg_options": {"test": "treat", "fdr": 0.1},
               "srna_deg_options": {"test": "exact", "min_log2fc": 2}}
        assert deg_settings(cfg, "sRNA") == {"test": "exact", "fdr": 0.1,
                                             "min_log2fc": 2.0, "prior_count": 2.0,
                                             "normalization": "tmm"}
        assert deg_settings(cfg, "RNA")["test"] == "treat"

    def test_empty_and_null_blocks(self):
        assert deg_settings({"deg_options": None, "srna_deg_options": None}, "sRNA") == \
            deg_settings({}, "sRNA")
        assert deg_settings({"srna_deg_options": {"fdr": None}}, "sRNA")["fdr"] == 0.05

    def test_test_name_is_case_insensitive(self):
        assert deg_settings({"deg_options": {"test": "QLF"}})["test"] == "qlf"

    @pytest.mark.parametrize("block,msg", [
        ({"test": "wald"}, "test must be one of"),
        ({"fdr": 0}, "fdr must be >"),
        ({"fdr": 1.5}, "at most 1"),
        ({"fdr": "x"}, "must be a number"),
        ({"fdr": float("nan")}, "must be a number"),
        ({"prior_count": "inf"}, "must be a number"),
        ({"min_log2fc": -1}, "min_log2fc must be >="),
        ({"prior_count": 0}, "prior_count must be >"),
        ({"min_log2fc": True}, "must be a number"),
        ({"logfc": 1}, "unknown key"),
    ])
    def test_rejects(self, block, msg):
        with pytest.raises(ValueError, match=msg):
            deg_settings({"deg_options": block})

    def test_srna_errors_name_its_block(self):
        with pytest.raises(ValueError, match="srna_deg_options.test"):
            deg_settings({"srna_deg_options": {"test": "wald"}}, "sRNA")

    def test_normalization_is_srna_s_own(self):
        cfg = {"srna_deg_options": {"normalization": "Mapped_Reads"}}
        assert deg_settings(cfg, "sRNA")["normalization"] == "mapped_reads"
        assert "normalization" not in deg_settings(cfg, "RNA")
        assert deg_settings({"srna_deg_options": {"normalization": None}}, "sRNA")["normalization"] == "tmm"
        with pytest.raises(ValueError, match="srna_deg_options.normalization must be one of tmm, mapped_reads"):
            deg_settings({"srna_deg_options": {"normalization": "rle"}}, "sRNA")
        with pytest.raises(ValueError, match=r"deg_options: unknown key\(s\) normalization"):
            deg_settings({"deg_options": {"normalization": "tmm"}})

    def test_not_a_mapping(self):
        with pytest.raises(ValueError, match="must be a mapping"):
            deg_settings({"deg_options": "qlf"})

    def test_zero_log2fc_allowed(self):
        assert deg_settings({"deg_options": {"min_log2fc": 0}})["min_log2fc"] == 0.0

    def test_args_order(self):
        assert deg_args(deg_settings({})) == ["qlf", "0.05", "1.0", "2.0"]
        assert deg_args(deg_settings({}, "sRNA")) == ["qlf", "0.05", "1.0", "2.0", "tmm"]


class TestRules:
    @pytest.mark.parametrize("smk,rule,var", [
        ("RNAseq.smk", "call_all_DEGs", "DEG_ARGS_RNA"),
        ("smallRNA.smk", "call_all_differential_srna_clusters", "DEG_ARGS_SRNA"),
    ])
    def test_rule_passes_settings_last(self, smk, rule, var):
        text = (REPO / "workflow" / "rules" / smk).read_text()
        block = text[text.index(f"rule {rule}:"):]
        block = block[:block.index("\nrule ", 1)]
        assert f"deg = {var}" in block
        assert "{params.deg}\n" in block

    def test_snakefile_resolves_both(self):
        text = (REPO / "workflow" / "Snakefile").read_text()
        assert 'DEG_ARGS_RNA = deg_args(deg_settings(config, "RNA"))' in text
        assert 'DEG_ARGS_SRNA = deg_args(deg_settings(config, "sRNA"))' in text

    @pytest.mark.parametrize("script,first", [("R_call_DEGs.R", 7), ("R_call_srna_DEGs.R", 9)])
    def test_scripts_read_settings_after_their_arguments(self, script, first):
        text = (SCRIPTS / script).read_text()
        assert f"deg_settings_from_args(args, {first})" in text


# --- epicc flags -------------------------------------------------------------

_EPICC_SRC = REPO / "epicc"


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_deg", str(_EPICC_SRC))
    spec = importlib.util.spec_from_loader("epicc_cli_deg", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_deg", mod)
    loader.exec_module(mod)
    return mod


epicc = _load_epicc()


def _parse(*argv):
    p = argparse.ArgumentParser()
    epicc.add_deg_options(p)
    return p.parse_args(list(argv))


class TestCli:
    def test_unset_by_default(self):
        args = _parse()
        assert (args.deg_test, args.deg_fdr, args.deg_min_log2fc) == (None, None, None)
        assert not [k for k, _ in epicc._collect_nested_overrides(args)
                    if str(k).startswith("deg_options")]

    def test_choices(self):
        assert _parse("--deg-test", "treat").deg_test == "treat"
        with pytest.raises(SystemExit):
            _parse("--deg-test", "wald")

    def test_merge_keeps_sibling_keys(self, tmp_path, monkeypatch):
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({"deg_options": {"test": "qlf", "fdr": 0.05,
                                                        "min_log2fc": 1, "prior_count": 3},
                                        "srna_deg_options": {"test": "exact"}}))
        monkeypatch.chdir(tmp_path)
        args = _parse("--deg-test", "treat", "--deg-min-log2fc", "0.58")
        args.options = str(opts)
        args.te_file = None
        merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
        assert merged["deg_options"] == {"test": "treat", "fdr": 0.05,
                                         "min_log2fc": 0.58, "prior_count": 3}
        assert merged["srna_deg_options"] == {"test": "exact"}

    def test_srna_flags_write_their_own_block(self, tmp_path, monkeypatch):
        opts = tmp_path / "opts.yaml"
        opts.write_text(yaml.safe_dump({"deg_options": {"test": "qlf"},
                                        "srna_deg_options": {"min_log2fc": 2}}))
        monkeypatch.chdir(tmp_path)
        args = _parse("--srna-deg-test", "exact", "--srna-deg-fdr", "0.1", "--deg-fdr", "0.01",
                      "--srna-deg-normalization", "mapped_reads")
        args.options = str(opts)
        args.te_file = None
        merged = yaml.safe_load(Path(epicc._prepare_options_file(args)).read_text())
        assert merged["srna_deg_options"] == {"min_log2fc": 2, "test": "exact", "fdr": 0.1,
                                              "normalization": "mapped_reads"}
        assert merged["deg_options"] == {"test": "qlf", "fdr": 0.01}
        # and sRNA keeps following RNA for the key neither sets
        assert deg_settings(merged, "sRNA")["prior_count"] == deg_settings(merged, "RNA")["prior_count"]

    def test_srna_flags_unset_by_default(self):
        args = _parse()
        assert (args.srna_deg_test, args.srna_deg_fdr, args.srna_deg_min_log2fc) == (None, None, None)
        with pytest.raises(SystemExit):
            _parse("--srna-deg-test", "wald")

    @pytest.mark.parametrize("parser", ["p_run", "p_val", "p_out"])
    def test_run_validate_and_output_take_them(self, parser):
        assert f"add_deg_options({parser})" in _EPICC_SRC.read_text()

    def test_output_parser_accepts_them(self):
        args = epicc.build_parser().parse_args([
            "output", "--plot-type", "go", "--input-file", "genes.txt",
            "--deg-test", "treat", "--srna-deg-min-log2fc", "2"])
        assert args.deg_test == "treat" and args.srna_deg_min_log2fc == 2.0

    def test_srna_clusters_output_runs_the_differential_step(self):
        target = epicc.OUTPUT_TYPES["srna-clusters"]["target"]
        assert target.endswith(
            "sRNA/chkpts/calling_differential_sRNA_clusters__{analysis_name}__{ref_genome}__on_{label}.done")
        smk = (REPO / "workflow" / "rules" / "smallRNA.smk").read_text()
        assert ("calling_differential_sRNA_clusters__{{analysis_name}}__{{ref_genome}}"
                "__on_{{target_name}}.done") in smk


# --- deg_common.R, where R and edgeR are installed ---------------------------

def _rscript_with_edger():
    candidates = [shutil.which("Rscript")]
    conda = REPO / ".snakemake" / "conda"
    if conda.is_dir():
        candidates += [str(p / "bin" / "Rscript") for p in sorted(conda.iterdir())
                       if (p / "lib" / "R" / "library" / "edgeR").is_dir()
                       and (p / "lib" / "R" / "library" / "ggplot2").is_dir()]
    for rs in candidates:
        if rs and os.path.exists(rs) and subprocess.run(
                [rs, "-e", "suppressMessages(library(edgeR)); library(ggplot2)"],
                capture_output=True).returncode == 0:
            return rs
    return None


RSCRIPT = _rscript_with_edger()
needs_edger = pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with edgeR and ggplot2")

R_CHECK = r"""
args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "deg_common.R"))
set.seed(1)
n <- 2000
mu <- rgamma(n, 2, 0.02)
fc <- rep(1, n); fc[1:100] <- 8; fc[101:200] <- 1/8; fc[201:260] <- 1.6
grp <- factor(rep(c("WT", "mut", "dbl"), each = 3), levels = c("WT", "mut", "dbl"))
counts <- sapply(seq_along(grp), function(k)
  rnbinom(n, mu = mu * (if (grp[k] == "mut") fc else 1), size = 10))
rownames(counts) <- paste0("g", 1:n)
colnames(counts) <- paste0(grp, "_", rep(1:3, 3))
out <- list()
for (test in c("qlf", "treat", "exact")) {
  s <- deg_settings_from_args(c("x", test, "0.05", "1", "2"), 2)
  y <- calcNormFactors(DGEList(counts, group = grp))
  prep <- deg_prepare(y, grp, s)
  tab <- deg_pair_table(prep, "mut", "WT")
  calls <- deg_calls(tab, s)
  up <- rownames(tab)[calls == "UP"]; down <- rownames(tab)[calls == "DOWN"]
  stopifnot(identical(colnames(tab), c("logFC", "logCPM", "PValue", "FDR")))
  stopifnot(all(tab$logFC[calls == "UP"] > 0), all(tab$logFC[calls == "DOWN"] < 0))
  if (test != "treat") stopifnot(all(abs(tab$logFC[calls != "No"]) >= 1))
  stopifnot(all(tab$FDR[calls != "No"] <= 0.05))
  shr <- deg_shrunk_log2fc(prep, "mut", "WT", rownames(tab))
  stopifnot(cor(shr, tab$logFC) > 0.9, mean(abs(shr)) < mean(abs(tab$logFC)))
  pdf(file.path(args[2], paste0("volcano_", test, ".pdf")))
  print(deg_volcano(prep, tab, calls, "mut", "WT"))
  dev.off()
  true_up <- sum(up %in% paste0("g", 1:100)); true_down <- sum(down %in% paste0("g", 101:200))
  # g201-g260 are 1.6-fold (log2 0.68): some cross |log2FC| >= 1 by chance
  null_calls <- sum(c(up, down) %in% paste0("g", 261:n))
  cat(test, length(up), length(down), true_up, true_down, null_calls, "\n")
}
"""


@needs_edger
def test_edger_helpers(tmp_path):
    script = tmp_path / "check.R"
    script.write_text(R_CHECK)
    proc = subprocess.run([RSCRIPT, str(script), str(SCRIPTS), str(tmp_path)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    rows = {ln.split()[0]: list(map(int, ln.split()[1:]))
            for ln in proc.stdout.splitlines() if ln.split() and ln.split()[0] in
            ("qlf", "treat", "exact")}
    assert set(rows) == {"qlf", "treat", "exact"}
    for test, (n_up, n_down, true_up, true_down, null_calls) in rows.items():
        # the 8-fold genes are found, in the right direction, and unchanged
        # genes make up about the FDR of the calls (0.05; allow for chance)
        assert true_up >= 90 and true_down >= 90, (test, rows[test])
        assert null_calls <= 0.1 * (n_up + n_down), (test, rows[test])
    # treat demands more than the post-hoc cutoff, never less
    assert rows["treat"][0] <= rows["qlf"][0] and rows["treat"][1] <= rows["qlf"][1]
    for test in rows:
        assert (tmp_path / f"volcano_{test}.pdf").stat().st_size > 0


@needs_edger
@pytest.mark.parametrize("groups,why", [
    ("WT mut", "no sample has a replicate"), ("WT WT", "there is only one sample"), ("WT WT mut", None)])
def test_what_can_be_compared(tmp_path, groups, why):
    """Two samples and a replicate of at least one, as deg_inputs.comparable,
    which plans the run, has it."""
    script = tmp_path / "comparable.R"
    script.write_text(r"""
args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "deg_common.R"))
cat(deg_comparable(factor(strsplit(args[2], " ")[[1]]), "genes"), "\n")
""")
    proc = subprocess.run([RSCRIPT, str(script), str(SCRIPTS), groups], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.split()[-1] == ("FALSE" if why else "TRUE")
    assert (f"WARNING: {why}" in proc.stdout) if why else ("WARNING" not in proc.stdout)
    assert comparable(pd.DataFrame({"levels_label": groups.split()})) == (why is None)


R_MDS = r"""
args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "deg_common.R"))
set.seed(2)
for (n in c(6, 3, 2)) {
  grp <- factor(rep(c("WT", "mut"), length.out = n))
  counts <- matrix(rnbinom(500 * n, mu = 50, size = 5), ncol = n)
  y <- calcNormFactors(DGEList(counts, group = grp))
  cat(n, deg_mds_pages(y, file.path(args[2], paste0("mds_", n, ".pdf")),
                       c("red", "blue")[as.integer(grp)], paste0("rep", seq_len(n)), "gene"), "\n")
}
"""


def _pdf_pages(path):
    import re
    return len(re.findall(rb"/Type\s*/Page[^s]", path.read_bytes()))


@needs_edger
def test_mds_plots_are_pages_of_one_pdf(tmp_path):
    """Dimensions 1-2 and 2-3, each with points and with replicate labels:
    four pages; with three libraries, no dimension 3; with two, plotMDS can't
    run, so one page saying so."""
    script = tmp_path / "mds.R"
    script.write_text(R_MDS)
    proc = subprocess.run([RSCRIPT, str(script), str(SCRIPTS), str(tmp_path)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    counts = [ln.split() for ln in proc.stdout.splitlines() if ln[:1].isdigit()]
    assert counts == [["6", "4"], ["3", "2"], ["2", "1"]]
    assert "fewer than four libraries" in proc.stdout
    assert "No MDS plot: 2 libraries" in proc.stdout
    assert _pdf_pages(tmp_path / "mds_6.pdf") == 4
    assert _pdf_pages(tmp_path / "mds_3.pdf") == 2
    assert _pdf_pages(tmp_path / "mds_2.pdf") == 1


R_FEW = r"""
args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "deg_common.R"))
what <- args[3]
counts <- data.frame(WT1 = c(90L, 40L, 0L), WT2 = c(80L, 50L, 0L), mut1 = c(9L, 45L, 0L), mut2 = c(8L, 52L, 1L),
                     row.names = c("a", "b", "c"))
if (what == "empty library") counts$mut1 <- 0L
if (what == "nothing left") counts <- setNames(as.data.frame(diag(4L) * 9L), names(counts))
kept <- deg_filter(counts, "regions")
cat("kept", rownames(kept), "\n")
for (n in seq_len(nrow(kept))) {
  y <- calcNormFactors(DGEList(kept[seq_len(n), , drop = FALSE], group = factor(c("WT", "WT", "mut", "mut"))))
  cat("pages", deg_mds_pages(y, file.path(args[2], "few.pdf"), rep("red", 4), names(kept), args[4]), "\n")
}
"""


@needs_edger
@pytest.mark.parametrize("feature", ["gene", "region"])
@pytest.mark.parametrize("what,said", [
    ("few regions", None), ("empty library", "mut1"), ("nothing left", "none of the 4 regions")])
def test_one_or_two_regions_and_empty_libraries(tmp_path, what, said, feature):
    script = tmp_path / "few.R"
    script.write_text(R_FEW)
    proc = subprocess.run([RSCRIPT, str(script), str(SCRIPTS), str(tmp_path), what, feature],
                          capture_output=True, text=True)
    if said:
        assert proc.returncode != 0 and said in proc.stderr, proc.stderr
        return
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert "kept a b \n" in proc.stdout and proc.stdout.count("pages 1 ") == 2
    assert f"No MDS plot: 1 {feature} (" in proc.stdout and f"No MDS plot: 2 {feature}s (" in proc.stdout


def test_rules_declare_one_mds_pdf():
    for rules, name in (("RNAseq.smk", "MDS_RNAseq_{{analysis_name}}_{{ref_genome}}.pdf"),
                        ("smallRNA.smk",
                         "MDS_sRNA_{{analysis_name}}_{{ref_genome}}__on_{{target_name}}.pdf")):
        text = (SCRIPTS.parent / "rules" / rules).read_text()
        assert name in text


# --- the DEG scripts end to end, where R has their packages ------------------

def _rscript_with_deg_packages():
    """An Rscript that can run R_call_DEGs.R / R_call_srna_DEGs.R (CONDA_ENV_RNA)."""
    pkgs = ("edgeR", "ggplot2", "gplots", "dplyr", "tidyr", "stringr", "RColorBrewer")
    candidates = [shutil.which("Rscript")]
    conda = REPO / ".snakemake" / "conda"
    if conda.is_dir():
        candidates += [str(p / "bin" / "Rscript") for p in sorted(conda.iterdir())
                       if all((p / "lib" / "R" / "library" / k).is_dir() for k in pkgs)]
    check = "suppressMessages({" + "; ".join(f"library({k})" for k in pkgs) + "})"
    for rs in candidates:
        if rs and os.path.exists(rs) and subprocess.run(
                [rs, "-e", check], capture_output=True).returncode == 0:
            return rs
    return None


RSCRIPT_DEG = _rscript_with_deg_packages()
needs_deg_r = pytest.mark.skipif(RSCRIPT_DEG is None,
                                 reason="no Rscript with the DEG scripts' packages")


def _synthetic_counts(differential, n=600, reps=3, seed=3):
    """Counts of two groups (WT, mut), every gene alike unless ``differential``,
    which makes the first 60 genes 8-fold higher in mut."""
    import random
    rnd = random.Random(seed)
    libs = [(g, f"{g}__rep{r}") for g in ("WT", "mut") for r in range(1, reps + 1)]
    rows = []
    for i in range(n):
        mu = rnd.uniform(50, 500)
        vals = []
        for g, _ in libs:
            m = mu * (8 if differential and g == "mut" and i < 60 else 1)
            vals.append(max(0, int(rnd.gauss(m, m ** 0.5 * 1.2))))
        rows.append((f"g{i}", vals))
    return libs, rows


def _samples_table(path, libs):
    path.write_text("Replicate\tSample\tColor\n"
                    + "".join(f"{rep}\t{g}\t{1 if g == 'WT' else 2}\n" for g, rep in libs))


@needs_deg_r
@pytest.mark.parametrize("differential,n", [(False, 600), (True, 600), (True, 1), (True, 2)])
def test_srna_deg_table_and_summary_always_written(tmp_path, differential, n):
    """With no differential cluster the DEG table of every pair and the
    summary are written header only, as the RNA-seq ones are. One or two
    regions are enough."""
    libs, rows = _synthetic_counts(differential, n=n)
    if n < 600:   # with reads outside the regions, both would only be scaled
        rows[-1] = (rows[-1][0], [500, 510, 490, 40, 45, 50])
    counts = tmp_path / "counts.txt"
    counts.write_text("Name\t" + "\t".join(r for _, r in libs) + "\n"
                      + "".join(f"{name}\t" + "\t".join(map(str, v)) + "\n" for name, v in rows))
    _samples_table(tmp_path / "samples.txt", libs)
    regions = tmp_path / "regions.txt"
    regions.write_text("Chr\tStart\tStop\tName\n"
                       + "".join(f"I\t{i * 100}\t{i * 100 + 50}\tg{i}\n" for i in range(len(rows))))
    out = tmp_path / "results"
    cluster_dir = out / "sRNA" / "clusters" / "an__G__on_tgt"
    cluster_dir.mkdir(parents=True)
    (out / "combined" / "plots").mkdir(parents=True)
    # of an earlier run, under the same analysis name
    optional = [cluster_dir / "unique_DEGs.txt",
                *(out / "combined" / "plots" / f"Heatmap_sRNA_{v}__an__G__on_tgt.pdf" for v in ("cpm", "zscore"))]
    for path in optional:
        path.write_text("old")
    proc = subprocess.run([RSCRIPT_DEG, str(SCRIPTS / "R_call_srna_DEGs.R"), str(counts),
                           str(tmp_path / "samples.txt"), "an", "G", "tgt", str(regions),
                           str(out), str(tmp_path / "genomes"), "qlf", "0.05", "1", "2", "tmm"],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    deg = cluster_dir / "DEG_WT_vs_mut.txt"
    summary = out / "sRNA" / "reports" / "summary_DEG_stats__an__G__on_tgt.txt"
    deg_lines = deg.read_text().splitlines()
    summary_lines = summary.read_text().splitlines()
    assert "DEG" in deg_lines[0].split("\t") and "Name" in deg_lines[0].split("\t")
    assert summary_lines[0].split("\t") == ["firstsample", "secondsample", "DEG", "Nb"]
    if differential and n > 1:   # a lone region is all of every library
        assert len(deg_lines) > 1 and len(summary_lines) > 1
    else:
        assert len(deg_lines) == 1 and len(summary_lines) == 1
        assert not any(path.exists() for path in optional)
    assert not any(path.exists() and path.read_bytes() == b"old" for path in optional)
    clear_comparison(out, "an", "G", "tgt")    # knows every file the script writes
    assert [p for p in out.rglob("*") if p.is_file()] == []


@needs_deg_r
def test_srna_normalization_for_a_mutant_without_sirnas(tmp_path):
    """70% of the clusters lose 90% of their reads, at one sequencing depth:
    TMM takes the loss for a smaller library and calls the unchanged clusters
    up; by the mapped reads, the lost ones are down."""
    import random
    rnd = random.Random(4)
    n, lost, depth = 500, 350, 200_000
    libs = [(g, f"{g}__rep{r}") for g in ("WT", "mut") for r in (1, 2, 3)]
    weight = [rnd.uniform(50, 500) for _ in range(n)]
    cols = []
    for g, _ in libs:
        w = [x * (0.1 if g == "mut" and i < lost else 1) for i, x in enumerate(weight)]
        mean = [x / sum(w) * depth * 0.5 if g == "WT" else x / sum(weight) * depth * 0.5 * 1.3
                for x in w]    # the rest of the reads fall outside the clusters
        cols.append([max(0, round(rnd.gauss(m, 0.12 * m + m ** 0.5))) for m in mean])
    counts, table, regions = (tmp_path / f for f in ("counts.txt", "samples.txt", "regions.txt"))
    counts.write_text("Name\t" + "\t".join(r for _, r in libs) + "\n" + "".join(
        f"c{i}\t" + "\t".join(str(c[i]) for c in cols) + "\n" for i in range(n)))
    regions.write_text("Chr\tStart\tStop\tName\n" + "".join(f"I\t{i}\t{i + 1}\tc{i}\n" for i in range(n)))

    def called(normalization, mapped=True):
        out = tmp_path / f"{normalization}{mapped}"
        (out / "sRNA" / "clusters" / "an__G__on_t").mkdir(parents=True)
        (out / "combined" / "plots").mkdir(parents=True)
        table.write_text("Replicate\tSample\tColor" + "\tMapped_reads" * mapped + "\n" + "".join(
            f"{r}\t{g}\t{1 if g == 'WT' else 2}" + f"\t{depth}" * mapped + "\n" for g, r in libs))
        proc = subprocess.run([RSCRIPT_DEG, str(SCRIPTS / "R_call_srna_DEGs.R"), str(counts), str(table), "an", "G",
                               "t", str(regions), str(out), str(tmp_path), "qlf", "0.05", "1", "2", normalization],
                              capture_output=True, text=True)
        if proc.returncode:
            return proc.stderr
        deg = pd.read_csv(out / "sRNA/clusters/an__G__on_t/DEG_WT_vs_mut.txt", sep="\t")
        ids = deg["Name"].str[1:].astype(int)
        # UP: higher in the first sample, WT
        return sum((ids < lost) & (deg["DEG"] == "UP")) / lost, sum((ids >= lost) & (deg["DEG"] == "DOWN")) / (n - lost)

    down, up = called("mapped_reads")
    assert down > 0.95 and up < 0.2, (down, up)
    down, up = called("tmm")
    assert down < 0.5 and up > 0.8, (down, up)
    assert "no Mapped_reads column" in called("mapped_reads", mapped=False)
    assert "unknown normalization: rle" in called("rle")


@needs_deg_r
@pytest.mark.parametrize("differential,wt", [(False, "WT"), (True, "WT"), (True, "NA")])
def test_rna_deg_table_and_summary_always_written(tmp_path, differential, wt):
    """Whatever the samples are called, NA included."""
    libs, rows = _synthetic_counts(differential)
    libs = [(wt if g == "WT" else g, rep) for g, rep in libs]
    counts = tmp_path / "counts.txt"
    counts.write_text("GID\t" + "\t".join(r for _, r in libs) + "\n"
                      + "".join(f"{name}\t" + "\t".join(map(str, v)) + "\n" for name, v in rows))
    _samples_table(tmp_path / "samples.txt", libs)
    genes = tmp_path / "genes.txt"
    genes.write_text("GID\tChr\tStart\tStop\tStrand\tLength\n"
                     + "".join(f"g{i}\tI\t{i * 100}\t{i * 100 + 50}\t+\t50\n" for i in range(len(rows))))
    out = tmp_path / "results"
    (out / "RNA" / "DEG").mkdir(parents=True)
    (out / "combined" / "plots").mkdir(parents=True)
    # of an earlier run, under the same analysis name
    heatmaps = [out / "combined" / "plots" / f"Heatmap_RNAseq_{v}__an__G.pdf" for v in ("cpm", "zscore")]
    for path in heatmaps:
        path.write_text("old")
    proc = subprocess.run([RSCRIPT_DEG, str(SCRIPTS / "R_call_DEGs.R"), str(counts),
                           str(tmp_path / "samples.txt"), "an", "G", str(genes), str(out),
                           "qlf", "0.05", "1", "2"], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    deg = (out / "RNA" / "DEG" / f"DEG_an__G__{wt}_vs_mut.txt").read_text().splitlines()
    summary = (out / "RNA" / "DEG" / "summary_DEG_stats__an__G.txt").read_text().splitlines()
    assert "DEG" in deg[0].split("\t") and summary[0].split("\t") == ["firstsample", "secondsample", "DEG", "Nb"]
    if differential:
        assert len(deg) > 2 and all(path.read_bytes().startswith(b"%PDF") for path in heatmaps)
    else:
        assert len(deg) == 1 and len(summary) == 1 and not any(path.exists() for path in heatmaps)
    clear_comparison(out, "an", "G")    # knows every file the script writes
    assert [p for p in out.rglob("*") if p.is_file()] == []


@needs_deg_r
@pytest.mark.parametrize("samples", [("WT", "mut", "mut2"), ("WT", "mut")])
def test_rna_without_replicates(tmp_path, samples):
    """No gene is compared, and the expression of a list of genes can still
    be plotted."""
    out = tmp_path / "results"
    for folder in ("RNA/DEG", "RNA/plots", "combined/plots"):
        (out / folder).mkdir(parents=True)
    counts, table, genes, wanted = (tmp_path / n for n in ("counts.txt", "samples.txt", "genes.txt", "list.txt"))
    counts.write_text("GID\t" + "\t".join(f"{s}__rep1" for s in samples) + "\n" + "".join(
        f"g{i}\t" + "\t".join(str(50 + 7 * i + 90 * j) for j in range(len(samples))) + "\n" for i in range(50)))
    table.write_text("Replicate\tSample\tColor\n" + "".join(
        f"{s}__rep1\t{s}\t{j}\n" for j, s in enumerate(samples, 1)))
    genes.write_text("GID\tChr\tStart\tStop\tStrand\tLength\n" + "".join(
        f"g{i}\tI\t{i}\t{i + 1}\t+\t1\n" for i in range(50)))
    wanted.write_text("g3\ng7\tmine\nmisspelt\n")
    calls = [["R_call_DEGs.R", counts, table, "an", "G", genes, out, "qlf", "0.05", "1", "2"],
             ["R_plot_expression_level.R", "an", "G", wanted, "list", out]]
    said = ""
    for script, *args in calls:
        proc = subprocess.run([RSCRIPT_DEG, str(SCRIPTS / script), *map(str, args)], capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr[-3000:]
        said += proc.stdout
    assert said.count("WARNING: no sample has a replicate") == 1
    assert "1 of the 3 genes" in proc.stderr and "left out: misspelt" in proc.stderr
    wanted.write_text("gene:g3\n")
    proc = subprocess.run([RSCRIPT_DEG, str(SCRIPTS / calls[1][0]), *map(str, calls[1][1:4]), "none", str(out)],
                          capture_output=True, text=True)
    assert proc.returncode != 0 and "None of the 1 genes" in proc.stderr
    made = {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()}
    assert made == {"RNA/DEG/unique_DEGs__an__G.txt", "RNA/DEG/ReadyToPlot__an__G.RData",
                    "combined/plots/MDS_RNAseq_an_G.pdf", "RNA/plots/plot_expression__an__G__list.pdf"}
    assert (out / "RNA/DEG/unique_DEGs__an__G.txt").read_text() == "GID\tSample\tDEG\n"


@needs_deg_r
def test_srna_without_replicates(tmp_path):
    out = tmp_path / "results"
    (out / "combined" / "plots").mkdir(parents=True)
    counts, table, regions = (tmp_path / n for n in ("counts.txt", "samples.txt", "regions.txt"))
    counts.write_text("Name\tWT__rep1\tmut__rep1\n" + "".join(f"r{i}\t{50 + i}\t{90 - i}\n" for i in range(9)))
    table.write_text("Replicate\tSample\tColor\nWT__rep1\tWT\t1\nmut__rep1\tmut\t2\n")
    regions.write_text("Chr\tStart\tStop\tName\n" + "".join(f"I\t{i}\t{i + 1}\tr{i}\n" for i in range(9)))
    proc = subprocess.run([RSCRIPT_DEG, str(SCRIPTS / "R_call_srna_DEGs.R"), str(counts), str(table), "an", "G", "tgt",
                           str(regions), str(out), str(tmp_path), "qlf", "0.05", "1", "2", "tmm"], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert "WARNING: no sample has a replicate" in proc.stdout and "no differential clusters" in proc.stdout
    made = {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()}
    assert made == {"combined/plots/MDS_sRNA_an_G__on_tgt.pdf"}
