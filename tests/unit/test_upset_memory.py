"""UpSet plots (issue #132): memory bounded by the 30 intersections drawn.

The scripts coloured intersection dots with one ComplexUpset query per
combination of a type's sample columns (2^k - 1; with 30 sRNA samples, 30
columns per size class, over a billion), and handed upset() every row, so its
rows x observed-intersections matrices grew with the data. Now upset_shown()
finds the shown intersections from the data, queries and rows are limited to
them, and upset_set_sizes() still counts the set-size bars over every row.

The R checks run where an Rscript with ComplexUpset is found (on PATH or in
the workflow's conda envs) and are skipped otherwise.
"""

import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"


def test_region_plot_queries_and_plots_only_shown_intersections():
    text = (SCRIPTS / "R_Upset_plot_regions.R").read_text()
    assert "shown<-upset_shown(mat, sets, n_intersections)" in text
    assert "upset_type_queries(shown$shown, sets," in text
    assert "mat<-mat[shown$keep, , drop=FALSE]" in text
    assert "n_intersections=n_intersections," in text
    assert "set_sizes = upset_set_size_panel(mat, sets, shown$totals, n_intersections," in text
    # the exclusive-mark colours are worked out before the rows are cut
    assert text.index("mat$exclusive_mark<-") < text.index("mat<-mat[shown$keep")
    assert "width = upset_page_width(n_intersections)" in text


def test_cluster_pages_query_and_plot_only_shown_intersections():
    # The sRNA script draws several pages (all size classes, one per class,
    # mixed sizes); each limits queries and rows to its shown intersections.
    text = (SCRIPTS / "R_Upset_plot_clusters.R").read_text()
    assert "n_intersections<-upset_n_intersections(args)" in text
    # page 1
    assert "shown<-upset_shown(mat, all_sets, n_intersections)" in text
    assert "upset_type_queries(shown$shown, all_sets," in text
    assert "mat_all<-mat_all[shown$keep, , drop=FALSE]" in text
    assert "set_sizes = upset_set_size_panel(mat_all, all_sets, shown$totals, n_intersections," in text
    assert text.index("mat_all$exclusive_mark<-") < text.index("mat_all<-mat_all[shown$keep")
    # every other page goes through draw_upset_page
    page = text[text.index("draw_upset_page <- function"):]
    assert "shown <- upset_shown(m, sets, n_intersections)" in page
    assert "ms <- m[shown$keep, , drop = FALSE]" in page
    assert "p <- upset(ms, sets," in page
    assert "set_sizes = upset_set_size_panel(ms, sets, shown$totals, n_intersections," in page
    assert text.count("n_intersections=n_intersections,") == 2
    # every page keeps its size-class legend
    assert "legend = FALSE" not in text


def test_profile_tier_covers_measured_peak():
    text = (REPO / "profiles" / "default" / "config.yaml").read_text()
    assert "  plotting_upset_regions: *intermediate" in text


def _rscript_with_complexupset():
    candidates = [shutil.which("Rscript")]
    conda = REPO / ".snakemake" / "conda"
    if conda.is_dir():
        candidates += [str(p / "bin" / "Rscript") for p in sorted(conda.iterdir())
                       if (p / "lib" / "R" / "library" / "ComplexUpset").is_dir()]
    for rs in candidates:
        if rs and os.path.exists(rs) and subprocess.run(
                [rs, "-e", "suppressMessages(library(ComplexUpset))"],
                capture_output=True).returncode == 0:
            return rs
    return None


RSCRIPT = _rscript_with_complexupset()
needs_r = pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with ComplexUpset")


def _run_r(code, tmp_path):
    f = tmp_path / "check.R"
    f.write_text(code)
    proc = subprocess.run([RSCRIPT, str(f), str(SCRIPTS)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return proc.stdout


@needs_r
def test_helpers(tmp_path):
    out = _run_r(r"""
suppressMessages({library(ComplexUpset); library(ggplot2)})
source(file.path(commandArgs(trailingOnly = TRUE)[1], "upset_common.R"))
sets <- c("Col-0_a", "Col-0_b", "B_x", "B_y")
rows <- list(c(1,2), c(1,2), c(1,2), c(1), c(3,4), c(3,4), c(1,3), c(2), c(4), c(1,2,3,4))
mat <- as.data.frame(t(sapply(rows, function(r) as.numeric(seq_along(sets) %in% r))))
colnames(mat) <- sets
s <- upset_shown(mat, sets, 3)
# sizes: {1,2}=3, {3,4}=2, then five of size 1 tied at the cutoff: all kept
stopifnot(identical(s$shown[1:2], c("1,2", "3,4")), length(s$shown) == 7)
stopifnot(all(s$keep), identical(unname(s$totals), c(6, 5, 4, 4)))
s2 <- upset_shown(mat, sets, 2)
stopifnot(identical(s2$shown, c("1,2", "3,4")), sum(s2$keep) == 5)
q <- upset_type_queries(s2$shown, sets, list(Col = sets[1:2], B = sets[3:4]),
                        c(Col = "red", B = "blue"))
stopifnot(length(q) == 2)
mixed <- upset_type_queries("1,3", sets, list(Col = sets[1:2], B = sets[3:4]), c(Col = "red", B = "blue"))
stopifnot(length(mixed) == 0)
# set sizes: drawn from the totals, keyed through upset()'s own set encoding
p <- upset_set_sizes(mat[s2$keep, ], sets, s2$totals, 2, "Total")
bars <- p$layers[[length(p$layers)]]$data
enc <- upset_data(mat[s2$keep, ], sets, n_intersections = 2, sort_sets = FALSE,
                  encode_sets = TRUE)$non_sanitized_labels
stopifnot(identical(unname(enc[bars$group]), sets), identical(bars$size, c(6, 5, 4, 4)))
cat("ok\n")
""", tmp_path)
    assert "ok" in out


def _write_inputs(d, n_samples, n_clusters, seed=1):
    rnd = random.Random(seed)
    types = ["21nt", "22nt", "24nt", "Others"]
    ids = [f"S{i}" for i in range(1, n_samples + 1)]
    groups = [ids[i:i + 3] for i in range(0, n_samples, 3)]
    pool = [list(range(len(groups)))] + [[g] for g in range(len(groups))]
    with open(d / "merged.txt", "w") as m, open(d / "annotated.txt", "w") as a:
        m.write("ClusterID\tSamples\n")
        a.write("RegionID\tCategory\tDistance\n")
        for c in range(n_clusters):
            t = rnd.choice(types)
            pat = rnd.choice(pool)
            members = [s for g in pat for s in groups[g] if rnd.random() < 0.9] or [groups[pat[0]][0]]
            m.write(f"C{c}\t{','.join(f'{s}_{t}' for s in members)}\n")
            # one in ten on a sequence without genes
            a.write(f"C{c}\tNo_gene\tNA\n" if c % 10 == 0 else
                    f"C{c}\t{rnd.choice(['Promoter', 'Gene_body', 'Terminator'])}\t{rnd.randint(-9000, 9000)}\n")
    return [":".join(types),
            ",".join(f"{s}_{t}={t}" for s in ids for t in types),
            ",".join(f"{s}={s}" for s in ids)]


@needs_r
def test_twenty_four_samples_plot_quickly(tmp_path):
    """24 samples give 24 columns per size class, 2^24 combinations each: only the
    shown intersections get a query, so the plot takes seconds."""
    args = _write_inputs(tmp_path, 24, 4000)
    out = tmp_path / "upset.pdf"
    proc = subprocess.run(
        [RSCRIPT, str(SCRIPTS / "R_Upset_plot_clusters.R"), str(tmp_path / "merged.txt"),
         str(tmp_path / "annotated.txt"), "sRNA", *args, str(out), "30", "TRUE", "FALSE", args[2]],
        capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert out.stat().st_size > 0


def _write_region_inputs(d, id_col, n_samples=6, n_regions=1500, seed=2, genes_missing=10):
    """ChIP-like regions: two marks, replicates rep1/rep2 per sample; one in
    ``genes_missing`` on a sequence without genes."""
    rnd = random.Random(seed)
    libs = [(f"S{i // 2}", f"rep{i % 2 + 1}", "H3K9me2" if i < n_samples // 2 else "H3K27me3")
            for i in range(n_samples)]
    ids = [f"{s}_ChIP_{m}_{r}__G" for s, r, m in libs]
    labels = [f"{s}_{m}_{r}" for s, r, m in libs]
    with open(d / "merged.txt", "w") as m, open(d / "annotated.txt", "w") as a:
        m.write(f"Chr\tStart\tStop\t{id_col}\tSamples\n")
        a.write("Chr\tStart\tStop\tRegionID\tDistance\tGene_strand\tGID\tCategory\n")
        for c in range(n_regions):
            members = [i for i in ids if rnd.random() < 0.4] or [ids[0]]
            m.write(f"chr1\t{c * 1000}\t{c * 1000 + 300}\tR{c}\t{','.join(members)}\n")
            a.write(f"chr1\t{c * 1000}\t{c * 1000 + 300}\tR{c}\t" + (
                    "NA\t.\tNA\tNo_gene\n" if c % genes_missing == 0 else
                    f"{rnd.randint(-9000, 9000)}\t+\tg{c}\t"
                    f"{rnd.choice(['Promoter', 'Gene_body', 'Terminator'])}\n"))
    types = sorted({m for _, _, m in libs})
    return [":".join(types),
            ",".join(f"{l}={m}" for l, (_, _, m) in zip(labels, libs)),
            ",".join(f"{i}={l}" for i, l in zip(ids, labels)),
            ],  ",".join(f"{l}={s}_{m}" for l, (s, _, m) in zip(labels, libs))


@needs_r
@pytest.mark.parametrize("env,id_col,genes_missing", [("ChIP", "PeakID", 10), ("RAMPAGE", "TSSID", 10),
                                                      ("ChIP", "PeakID", 1)])
def test_region_plot_draws(tmp_path, env, id_col, genes_missing):
    """Regions on sequences without genes included, or nothing but them."""
    args, groups = _write_region_inputs(tmp_path, id_col, genes_missing=genes_missing)
    out = tmp_path / "upset.pdf"
    proc = subprocess.run(
        [RSCRIPT, str(SCRIPTS / "R_Upset_plot_regions.R"), str(tmp_path / "merged.txt"),
         str(tmp_path / "annotated.txt"), env, *args, str(out), "30", "", "", groups],
        capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert out.stat().st_size > 0
