"""The DMR scripts on made-up methylation: long-read reports, which list the
covered cytosines only, reports whose chromosomes come in different orders, and
a sweep where a context has DMRs in one direction only.

They run in a rule env with DMRcaller (epibutton_mc.yaml), as
test_cache_mc_context.py does."""

import json
import subprocess
from pathlib import Path

import pytest

from tests.unit.test_cache_mc_context import ENV, pytestmark  # noqa: F401

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"

MAKE = r"""
suppressPackageStartupMessages(library(GenomicRanges))
set.seed(2)
granges <- function(chrs, pos, rate, depth) {
    n <- length(chrs); N <- as.integer(rpois(n, depth) + 1)
    GRanges(factor(chrs, levels = c("Chr1", "Chr2", "Chr3")), IRanges(pos, width = 1), strand = "+",
            context = factor(rep("CG", n), levels = c("CG", "CHG", "CHH")),
            readsM = rbinom(n, N, rate), readsN = N, trinucleotide_context = rep("CGA", n))
}
"""


def rscript(tmp_path, *args, code=None):
    if code is not None:
        (tmp_path / "make.R").write_text(MAKE + code)
        args = (tmp_path / "make.R",)
    env = {"PATH": f"{ENV / 'bin'}:/usr/bin:/bin", "HOME": str(tmp_path)}
    proc = subprocess.run([str(ENV / "bin" / "Rscript"), *map(str, args)], cwd=tmp_path, env=env,
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr[-3000:]
    return proc


@pytest.mark.parametrize("covered", [1, 0.93])
def test_replicates_with_other_cytosines(tmp_path, covered):
    """Two replicates a sample, each missing other cytosines (dmC) or none."""
    rscript(tmp_path, code=f"""
n <- 4000; p <- sample(c(0.05, 0.9), n, TRUE); q <- p; p[1001:1400] <- 0.05; q[1001:1400] <- 0.95
for (k in 1:4) {{
    g <- granges(rep("Chr1", n), seq_len(n) * 12, if (k <= 2) p else q, 12)
    saveRDS(g[runif(n) < {covered}], sprintf("d%d.rds", k))
}}""")
    (tmp_path / "sizes").write_text("Chr1\t60000\n")
    rscript(tmp_path, SCRIPTS / "R_call_DMRs_pair.R", 1, "CG", "sizes", "dmrs.txt", "counts.txt", 0.3, 5, 100, 0.01,
            200, 50, 3, 300, 0.7, -1, 2, "d1.rds", "d2.rds", "d3.rds", "d4.rds")
    rows = [line.split("\t") for line in (tmp_path / "dmrs.txt").read_text().splitlines()]
    rows = [(int(r[1]), int(r[2])) for r in rows if r[1].isdigit()]
    assert rows and all(11500 < start < end < 17300 for start, end in rows), rows
    assert sum(end - start for start, end in rows) > 4000


def test_the_threshold_does_not_depend_on_the_order_of_chromosomes(tmp_path):
    rscript(tmp_path, code="""
n <- 3000; chrs <- c("Chr1", "Chr2", "Chr3"); rate <- lapply(chrs, function(x) sample(c(0.05, 0.9), n, TRUE))
names(rate) <- chrs
make <- function(order, file) saveRDS(do.call(c, lapply(order, function(x)
    granges(rep(x, n), seq_len(n) * 10, rate[[x]], 15))), file)
make(chrs, "a.rds"); make(chrs, "same.rds"); make(c("Chr3", "Chr1", "Chr2"), "other.rds")""")
    found = {}
    for name in ("same", "other"):
        rscript(tmp_path, SCRIPTS / "R_calibrate_dmr_min_diff.R", "CG", f"{name}.json", 3, 1, "a.rds", f"{name}.rds")
        got = json.loads((tmp_path / f"{name}.json").read_text())
        found[name] = next(v for k, v in got.items() if "min_diff" in k or "threshold" in k)
    assert found["other"] == pytest.approx(found["same"], abs=0.02) and found["other"] < 0.5


def test_the_sweep_summary_keeps_both_directions(tmp_path):
    """CG loses methylation in one region, CHG in one and gains in another."""
    rscript(tmp_path, code="""
n <- 4000
for (k in 1:2) {
    d <- do.call(rbind, lapply(c("CG", "CHG"), function(x) {
        p <- rep(0.5, n)
        if (k == 2) { p[1001:1300] <- 0.02; if (x == "CHG") p[2001:2300] <- 0.98 }
        N <- rpois(n, 20) + 2; m <- rbinom(n, N, p)
        data.frame("Chr1", seq_len(n) * 12 + (x == "CHG"), "+", m, N - m, x, "CNN")
    }))
    write.table(d[order(d[[2]]), ], sprintf("cx%d.txt", k), sep = "\\t", quote = FALSE, row.names = FALSE,
                col.names = FALSE)
}""")
    (tmp_path / "sizes").write_text("Chr1\t60000\n")
    (tmp_path / "out" / "mC" / "DMRs").mkdir(parents=True)
    rscript(tmp_path, SCRIPTS / "R_call_DMRs_custom.R", 1, "sizes", "CG,CHG", "A", "B", 1, 1, "out", 5, 0.01, 200, 50,
            3, "CG=0.3,CHG=0.2", "cx1.txt", "cx2.txt")
    lines = (tmp_path / "out/mC/DMRs/summary__A__vs__B__DMRs.txt").read_text().splitlines()
    head = lines[0].split("\t")
    rows = [dict(zip(head, line.split("\t"))) for line in lines[1:]]
    assert len(rows) == 12
    for row in rows:
        assert (int(row["CG_DMRs"]) > 0) == (row["Type"] == "hyper"), row
        assert int(row["CHG_DMRs"]) > 0, row


def test_replicates_are_pooled_on_every_cytosine(tmp_path):
    """One replicate against two (no replicate model): the pools keep the
    cytosines that a replicate lacks, and sum the reads of those it has."""
    rscript(tmp_path, code=f"""
suppressPackageStartupMessages(library(DMRcaller))
source("{SCRIPTS}/dmr_common.R")
g <- lapply(1:3, function(k) granges(rep("Chr1", 100), 1:100, 0.5, 10))
g[[2]] <- g[[2]][1:70]; g[[3]] <- g[[3]][31:100]
pools <- pool_samples(list(g[1], g[2:3]))
stopifnot(lengths(pools) == 100, identical(start(pools[[1]]), start(pools[[2]])),
          pools[[1]]$readsN == g[[1]]$readsN,
          pools[[2]]$readsN == c(g[[2]]$readsN, integer(30)) + c(integer(30), g[[3]]$readsN),
          pools[[2]]$readsM == c(g[[2]]$readsM, integer(30)) + c(integer(30), g[[3]]$readsM))
""")


@pytest.mark.parametrize("script", ["pair", "custom"])
def test_dmr_in_cytosines_one_replicate_lacks(tmp_path, script):
    rscript(tmp_path, code="""
n <- 4000; p <- rep(0.5, n); q <- p; q[1001:1400] <- 0.98
for (k in 1:3) {
    g <- granges(rep("Chr1", n), seq_len(n) * 12, if (k == 1) p else q, 20)
    if (k == 3) g <- g[c(1:1000, 1401:n)]
    saveRDS(g, sprintf("d%d.rds", k))
    write.table(data.frame("Chr1", start(g), "+", g$readsM, g$readsN - g$readsM, "CG", "CGA"),
                sprintf("d%d.txt", k), sep = "\\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}""")
    (tmp_path / "sizes").write_text("Chr1\t60000\n")
    (tmp_path / "out" / "mC" / "DMRs").mkdir(parents=True)
    if script == "pair":
        rscript(tmp_path, SCRIPTS / "R_call_DMRs_pair.R", 1, "CG", "sizes", "dmrs.txt", "counts.txt", 0.3, 5, 100,
                0.01, 200, 50, 3, 300, 0.7, -1, 1, "d1.rds", "d2.rds", "d3.rds")
        found = tmp_path / "dmrs.txt"
    else:
        rscript(tmp_path, SCRIPTS / "R_call_DMRs_custom.R", 1, "sizes", "CG", "A", "B", 1, 2, "out", 5, 0.01, 200, 50,
                3, "CG=0.3", "d1.txt", "d2.txt", "d3.txt")
        found = tmp_path / "out/mC/DMRs/A__vs__B__CG_DMRs_bins_100.txt"
    rows = [line.split("\t") for line in found.read_text().splitlines()[1:]]
    assert rows and all(11500 < int(r[1]) < int(r[2]) < 17300 for r in rows), rows
    assert sum(int(r[2]) - int(r[1]) for r in rows) > 4000


@pytest.mark.parametrize("script", ["R_call_DMRs_pair_metilene.R", "R_call_DMRs_pair.R"])
def test_a_hash_in_a_chromosome_name(tmp_path, script):
    """Pangenomes name them B73#0#chr1: '#' starts no comment here."""
    chrom = "B73#0#chr1"
    rscript(tmp_path, code=f"""
n <- 4000; p <- sample(c(0.05, 0.9), n, TRUE); q <- p; p[1001:1400] <- 0.05; q[1001:1400] <- 0.95
for (k in 1:4) {{
    g <- granges(rep("Chr1", n), seq_len(n) * 12, if (k <= 2) p else q, 12)
    seqlevels(g) <- "Chr1"; seqlevels(g) <- "{chrom}"
    saveRDS(g, sprintf("d%d.rds", k))
}}""")
    (tmp_path / "sizes").write_text(f"{chrom}\t60000\n")
    rscript(tmp_path, SCRIPTS / script, 1, "CG", "sizes", "dmrs.txt", "counts.txt", 0.3, 5, 100, 0.01,
            200, 50, 3, 300, 0.7, -1, 2, "d1.rds", "d2.rds", "d3.rds", "d4.rds")
    rows = [line.split("\t") for line in (tmp_path / "dmrs.txt").read_text().splitlines()][1:]
    assert rows and {r[0] for r in rows} == {chrom}
