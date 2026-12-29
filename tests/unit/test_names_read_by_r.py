"""Names stay the text they are when R reads them from a table: a level, a
sample or a gene may be called 01, 1.10, T, F or NA, which read.delim would
turn into a number, a logical or a missing value."""

import ast
import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"


def _rscript_with(*packages):
    """An Rscript that has the packages: the one on PATH or a rule env's."""
    conda = REPO / ".snakemake" / "conda"
    found = [shutil.which("Rscript"), *(str(p / "bin" / "Rscript") for p in sorted(conda.glob("*")))]
    check = "suppressMessages({" + "; ".join(f"library({p})" for p in packages) + "})"
    return next((r for r in found if r and os.path.exists(r)
                 and subprocess.run([r, "-e", check], capture_output=True).returncode == 0), None)


R_PLOTS = _rscript_with("dplyr", "tidyr", "ggplot2", "RColorBrewer")
R_BASE = _rscript_with("dplyr")
# columns that read.delim would take for numbers, logicals and missing values
NAMES = [["01", "1", "1.10", "1.1"], ["T", "F"], ["NA", "x"]]
each_kind = pytest.mark.parametrize("names", NAMES, ids=["numbers", "logicals", "missing"])


def _run(rscript, tmp_path, code):
    script = tmp_path / "run.R"
    script.write_text(code)
    proc = subprocess.run([rscript, str(script)], capture_output=True, text=True, cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return proc.stdout.splitlines()


def _source(script, *args):
    """R lines that run a script of the pipeline, its functions kept."""
    given = ", ".join(f'"{a}"' for a in args)
    return f"""
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c({given}) else "--file={SCRIPTS}/{script}"
source("{SCRIPTS}/{script}")
"""


# cowplot, which lays the two mapping plots out, is stood in for
NO_COWPLOT = """
library <- function(package, ...) if (deparse(substitute(package)) != "cowplot")
  base::library(package = deparse(substitute(package)), character.only = TRUE)
ggdraw <- function() ggplot()
draw_label <- function(...) NULL
plot_grid <- function(title, plot1, plot2, ...) plot2
"""
needs_plots = pytest.mark.skipif(R_PLOTS is None, reason="no Rscript with dplyr, tidyr and ggplot2")


@needs_plots
@each_kind
def test_peak_stats(tmp_path, names):
    """One group of bars per sample, named as in the sheet."""
    table = tmp_path / "peaks.txt"
    table.write_text(
        "Group\tLevels\tMark\tReference_genome\tPeaks_in_Rep1\tPeaks_in_Rep2\tPeaks_in_merged\t"
        "Peaks_in_pseudo_reps\tPeaks_in_idr\tSelected_peaks\n"
        + "".join(f"{n}\t{n}\tT\tg\t{i}\t0\t10\t8\tNA\t7 (70%)\n" for i, n in enumerate(names, 1)))
    out = _run(R_PLOTS, tmp_path, _source("R_peak_stats.R", table, "an", tmp_path / "p.pdf", "ChIP") + f"""
d <- as.data.frame(plot.peak.stats("{table}", "an")$data)
rep1 <- d[d$Peak_type == "Rep1", ]
cat(paste("ROW", rep1$Label, rep1$Group, rep1$Number, sep = "|"), sep = "\\n")
cat("IDR", sum(is.na(d$Number[d$Peak_type == "IDR"])), "Selected", unique(d$Number[d$Peak_type == "Selected"]), "\\n")
""")
    assert {r for r in out if r.startswith("ROW")} == {f"ROW|{n} T|{n}|{i}" for i, n in enumerate(names, 1)}
    assert f"IDR {len(names)} Selected 7 " in out


@needs_plots
@each_kind
def test_mapping_stats(tmp_path, names):
    """One bar per replicate, named as in the sheet, and none for a sample
    without statistics."""
    table = tmp_path / "map.txt"
    rows = [f"{n}\t{n}\tNA\t1.10\tg\t{1000 + i}\t900 (90%)\t800 (80%)\t700 (70%)\treads\n" for i, n in enumerate(names)]
    rows.append(f"{names[0]}\t{names[0]}\tNA\t2\tg\tNA\tNA\tNA\tNA\treads\n")
    table.write_text("Group\tLevels\tSample\tRep\tReference_genome\tTotal_reads\tPassing_filtering\t"
                     "All_mapped_reads\tUniquely_mapped_reads\tInput\n" + "".join(rows))
    out = _run(R_PLOTS, tmp_path, NO_COWPLOT + _source("R_mapping_stats.R", table, "an", tmp_path / "p.pdf") + f"""
d <- as.data.frame(plot.mapping.stats("{table}", "an")$data)
u <- d[d$Read_type == "Uniquely mapped", ]
cat(paste("ROW", u$Label, u$Total_reads, u$Count, sep = "|"), sep = "\\n")
""")
    assert {r for r in out if r.startswith("ROW")} == {
        f"ROW|{n} NA 1.10|{1000 + i}|700" for i, n in enumerate(names)}


@needs_plots
@pytest.mark.parametrize("levels,drawn", [
    (["0", "10", "20", "5"], ["0", "5", "10", "20"]), (["0.25", "0.5", "01"], ["0.25", "0.5", "01"]),
    (["x10", "x2", "5"], ["5", "x10", "x2"]), (["1", "10", "NA"], ["1", "10", "NA"])])
def test_numbers_are_drawn_in_their_order(tmp_path, levels, drawn):
    """Time points and replicates go by number, in both statistics plots."""
    mapping, peaks = tmp_path / "map.txt", tmp_path / "peaks.txt"
    mapping.write_text("Group\tLevels\tSample\tRep\tReference_genome\tTotal_reads\tPassing_filtering\t"
                       "All_mapped_reads\tUniquely_mapped_reads\tInput\n" + "".join(
                           f"{n}\t{n}\tRNAseq\t{r}\tg\t1000\t900 (90%)\t800 (80%)\t700 (70%)\treads\n"
                           for n in levels for r in (1, 10, 2)))
    peaks.write_text("Group\tLevels\tMark\tReference_genome\tPeaks_in_Rep1\tPeaks_in_Rep2\tPeaks_in_merged\t"
                     "Peaks_in_pseudo_reps\tPeaks_in_idr\tSelected_peaks\n"
                     + "".join(f"{n}\t{n}\tT\tg\t5\t6\t10\t8\t3\t7 (70%)\n" for n in levels))
    out = _run(R_PLOTS, tmp_path, NO_COWPLOT + _source("R_mapping_stats.R", mapping, "an", tmp_path / "m.pdf") + f"""
d <- plot.mapping.stats("{mapping}", "an")$data
cat("MAP", levels(d$Group), "\\n")
cat("BARS", gsub(" RNAseq ", "_", levels(d$Label)), "\\n")
""" + _source("R_peak_stats.R", peaks, "an", tmp_path / "p.pdf", "ChIP") + f"""
cat("PEAKS", levels(plot.peak.stats("{peaks}", "an")$data$Group), "\\n")
""")
    said = {line.split()[0]: line.split()[1:] for line in out if line.split()[:1] in (["MAP"], ["BARS"], ["PEAKS"])}
    assert said == {"MAP": drawn, "PEAKS": drawn, "BARS": [f"{n}_{r}" for n in drawn for r in (1, 2, 10)]}


GENES = [["001", "01", "1", "1e3"], ['a"b', "x", '"c', "NA"]]


def _call(script, start):
    """The first call of a script that starts with `start`, up to its closing bracket."""
    text = (SCRIPTS / script).read_text()
    i = text.index(start)
    depth = 0
    for j in range(text.index("(", i), len(text)):
        depth += {"(": 1, ")": -1}.get(text[j], 0)
        if depth == 0:
            return text[i:j + 1]
    raise AssertionError(start)


@pytest.mark.skipif(R_BASE is None, reason="no Rscript with dplyr")
@pytest.mark.parametrize("script,start,ids,header", [
    ("R_call_DEGs.R", "genecount<-read.delim(args[1]", "rownames(genecount)", "GID\tA\tB"),
    ("R_call_DEGs.R", "ref_genes<-read.delim(args[5]", "ref_genes$GID", "GID\tStart\tChr\tStrand"),
    ("R_gene_expression_rpkm.R", "counts <- read.delim(args[1]", "counts$GID", "GID\tA\tB"),
    ("R_gene_expression_rpkm.R", "genes <- read.delim(args[3]", "genes$GID", "GID\tLength\tChr"),
    ("R_call_srna_DEGs.R", "genecount<-read.delim(args[1]", "rownames(genecount)", "Name\tA\tB"),
    ("R_call_srna_DEGs.R", "region_file<-read.delim(filename, header = TRUE", "region_file$Name", "Name\tA\tB"),
    ("R_GO_analysis.R", "genecount<-read.delim(backgroundfile", "rownames(genecount)", "GID\tA\tB"),
    ("R_GO_analysis.R", "info<-read.delim(", "info$V1", None),
    ("R_build_GO_database.R", "gaf<-read.delim(", "gaf$V1", None),
    ("R_build_GO_database.R", "genes<-read.delim(", "genes$GID", "GID\tA\tChr"),
])
@pytest.mark.parametrize("names", GENES, ids=["numbers", "quotes"])
def test_ids_are_whole(tmp_path, script, start, ids, header, names):
    """Every ID a script reads is the text of its table."""
    if script == "R_build_GO_database.R":   # a missing ID there is one
        names = [g for g in names if g != "NA"]
    table = tmp_path / "t.txt"
    columns = header.count("\t") if header else 2
    table.write_text((header + "\n" if header else "")
                     + "".join(g + "\t1" * columns + "\n" for g in names))
    out = _run(R_BASE, tmp_path, f"""
suppressMessages(library(dplyr))
args <- rep("{table}", 8); filename <- backgroundfile <- "{table}"; godir <- "{tmp_path}"; dbname <- "db"
file.path <- function(...) "{table}"
{_call(script, start)}
stopifnot(!anyNA({ids}))   # a missing ID would be printed as the text NA
cat(paste0("ID:", {ids}), sep = "\\n")
""")
    assert [r[3:] for r in out if r.startswith("ID:")] == names


@pytest.mark.skipif(R_BASE is None, reason="no Rscript with dplyr")
@pytest.mark.parametrize("script,start,names", [
    ("R_call_DMRs_custom.R", "chromsizes<-read.table(", "chromsizes$chr"),
    ("R_call_DMRs_pair.R", "chromsizes <- read.table(", "chromsizes$chr"),
    ("R_call_DMRs_pair_metilene.R", "read.table(output_tsv", "res$Chr"),
])
def test_chromosome_names_are_whole(tmp_path, script, start, names):
    table = tmp_path / "t.txt"
    wide = "metilene" in script
    table.write_text("".join(f"{c}\t100" + "\t1" * (8 if wide else 0) + "\n" for c in ("01", "02")))
    call = _call(script, start)
    out = _run(R_BASE, tmp_path, f"""
args <- rep("{table}", 8); chromsizes_path <- output_tsv <- "{table}"
out_cols <- paste0("c", 1:10); out_cols[1] <- "Chr"
{"res <- " if wide else ""}{call}
cat(paste0("ID:", {names}), sep = "\\n")
""")
    assert [r for r in out if r.startswith("ID:")] == ["ID:01", "ID:02"]


@pytest.mark.skipif(_rscript_with("edgeR", "ggplot2", "RColorBrewer") is None, reason="no Rscript with edgeR")
def test_every_sample_has_a_colour_of_its_own(tmp_path):
    out = _run(_rscript_with("edgeR", "ggplot2", "RColorBrewer"), tmp_path, f"""
source("{SCRIPTS}/deg_common.R")
for (n in c(2, 74, 75, 200)) {{
  col <- deg_sample_colors(rep(seq_len(n), each = 2))
  invisible(col2rgb(col))
  cat("N", n, length(col), sum(is.na(col)), length(unique(col)), "\\n")
}}
""")
    assert [r.split()[1:] for r in out if r.startswith("N ")] == [
        [str(n), str(2 * n), "0", str(n)] for n in (2, 74, 75, 200)]


def _shell_of(rules, rule):
    body = (REPO / "workflow" / "rules" / rules).read_text()
    body = body[body.index(f"rule {rule}:"):]
    start = body.index('shell:\n        """') + len("shell:\n        ")
    return ast.literal_eval(body[start:body.index('"""', start + 3) + 3])


def test_the_srna_deg_log_is_written(tmp_path):
    """The rule's log holds what edgeR printed, and a failure is one."""
    from types import SimpleNamespace as NS
    for status in (0, 1):
        bindir = tmp_path / f"bin{status}"
        bindir.mkdir()
        (bindir / "Rscript").write_text(f"#!/bin/bash\necho from edgeR\necho a warning >&2\nexit {status}\n")
        (bindir / "Rscript").chmod(0o755)
        log, done = tmp_path / f"{status}.log", tmp_path / f"{status}.done"
        text = _shell_of("smallRNA.smk", "call_all_differential_srna_clusters").format(
            input=NS(srna_counts="c", srna_samples="s"), output=NS(touch=done), log=log, SCRIPTS_FOLDER="scripts",
            params=NS(analysis_name="an", ref_genome="G", target_name="t", region_file="r", deg="qlf"),
            config={"output_dir": "results", "genome_dir": "genomes"})
        proc = subprocess.run(["bash", "-c", "set -euo pipefail\n" + text], capture_output=True, text=True,
                              cwd=tmp_path, env={**os.environ, "PATH": f"{bindir}:{os.environ['PATH']}"})
        assert (proc.returncode == 0) == (status == 0) == done.exists()
        assert "from edgeR" in log.read_text() and "a warning" in log.read_text()
