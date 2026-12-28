"""Browser extra tracks are drawn on the plot's own chromosome (#116).

Gviz renames a track's chromosomes UCSC-style when the track is built, unless
options(ucscChromosomeNames=FALSE) is already set: Chr1 becomes chr1, and
names like scaffold_1 are refused. R_browser_plot.R set the option only
after building the extra BED tracks, so on a Chr1-named genome they sat on
chr1 while the plot showed Chr1, and were drawn empty.
"""

import importlib.util
import re
import os
import shutil
import subprocess
import sys
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "scripts" / "R_browser_plot.R"


def test_option_set_before_any_track():
    text = SCRIPT.read_text()
    opt = text.index("options(ucscChromosomeNames=FALSE)")
    for call in ("AnnotationTrack(", "DataTrack(", "GeneRegionTrack", "GenomeAxisTrack("):
        assert opt < text.index(call), call


def _load_epicc():
    loader = SourceFileLoader("epicc_cli_browser", str(REPO / "epicc"))
    spec = importlib.util.spec_from_loader("epicc_cli_browser", loader)
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("epicc_cli_browser", mod)
    loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("flag", ["--extra-tracks-colors", "--extra-tracks-colours",
                                  "--extra-tracks-color", "--extra-tracks-colour"])
def test_colour_spellings(flag):
    epicc = _load_epicc()
    args = epicc.build_parser().parse_args(
        ["output", "--plot-type", "browser", "--input-file", "r.bed",
         "--extra-tracks", "a.bed", flag, "red"])
    assert args.extra_tracks_colors == ["red"]


def _rscript_with_gviz():
    candidates = [shutil.which("Rscript")]
    conda = REPO / ".snakemake" / "conda"
    if conda.is_dir():
        candidates += [str(p / "bin" / "Rscript") for p in sorted(conda.iterdir())
                       if (p / "lib" / "R" / "library" / "Gviz").is_dir()]
    for rs in candidates:
        if rs and os.path.exists(rs) and subprocess.run(
                [rs, "-e", "suppressMessages({library(Gviz); library(txdbmaker)})"],
                capture_output=True).returncode == 0:
            return rs
    return None


RSCRIPT = _rscript_with_gviz()


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with Gviz")
@pytest.mark.parametrize("chrom,track,extra", [
    ("Chr1", "WT", "My peaks"), ("scaffold_1", "WT", "My peaks"), ("Chr1", "NA", "NA"),
    ("Chr1", "01", "01"), ("Chr1", "T", "T")])
def test_extra_track_features_reach_the_plot(tmp_path, chrom, track, extra):
    """Plot a locus with one extra BED track and check, from the Gviz track
    list the script draws, that its features are on the plotted chromosome.
    A track may be named NA, 01 or T."""
    probe = tmp_path / "probe.R"
    probe.write_text(f"""
suppressMessages(library(rtracklayer))
gr <- GenomicRanges::GRanges("{chrom}", IRanges::IRanges(seq(1000, 9950, by = 50), width = 50), score = 1)
GenomeInfoDb::seqlengths(gr) <- c({chrom} = 20000)
export.bw(gr, "{tmp_path}/s.bw")
# Record what plotTracks is handed, then let it draw.
orig <- Gviz::plotTracks
assignInNamespace("plotTracks", function(trackList, ...) {{
  ex <- Filter(function(t) is(t, "AnnotationTrack") && names(t) == "{extra}", trackList)[[1]]
  stopifnot(any(vapply(trackList, function(t) is(t, "DataTrack") && names(t) == "{track}", NA)))
  writeLines(c(as.character(unique(GenomicRanges::seqnames(ranges(ex)))), length(ranges(ex))),
             "{tmp_path}/probe.txt")
  orig(trackList, ...)
}}, ns = "Gviz")
plotTracks <- get("plotTracks", envir = asNamespace("Gviz"))
""")
    (tmp_path / "tracks.txt").write_text(
        "Name\tPath\tBackcolor\tTrackcolor\tFillcolorplus\tFillcolorminus\tYmin\tYmax\n"
        f"{track}\t{tmp_path}/s.bw\tblue\tblue\tblue\tblue\t0\t2\n")
    (tmp_path / "tes.bed").write_text(f"{chrom}\t4000\t6000\tTE1\t0\t+\n")
    (tmp_path / "extra.bed").write_text(f"{chrom}\t2000\t3500\tpeakA\n{chrom}\t7000\t8000\tpeakB\n")
    (tmp_path / "extras.txt").write_text(f"Label\tColor\tPath\n{extra}\t#d62728\t{tmp_path}/extra.bed\n")
    for f in ("genes.gff", "hs.txt", "hw.txt"):
        (tmp_path / f).write_text("")
    # Run the browser script after the probe, in one R session.
    runner = tmp_path / "run.R"
    runner.write_text(
        f'source("{probe}")\n'
        f'commandArgs <- function(trailingOnly = FALSE) c("{tmp_path}/tracks.txt", "{tmp_path}/genes.gff", '
        f'"{tmp_path}/tes.bed", "t", "{tmp_path}/out.pdf", "{tmp_path}/hs.txt", "{tmp_path}/hw.txt", '
        f'"{tmp_path}/extras.txt")\n'
        f'source("{SCRIPT}")\n')
    proc = subprocess.run([RSCRIPT, str(runner)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    seqname, n = (tmp_path / "probe.txt").read_text().split()
    assert seqname == chrom and int(n) == 2
    assert "differ" not in proc.stderr


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with Gviz")
def test_highlights_widest_first_and_a_short_title_strip(tmp_path):
    """Gviz draws highlight boxes in the order given, each fill over the ones
    before: a box inside a larger one drawn after it was hidden. The widest go
    first, each keeping its colour (the file's first region blue). The title
    takes a strip of half an inch, not plotTracks' top tenth of the page."""
    probe = tmp_path / "probe.R"
    probe.write_text(f"""
suppressMessages(library(rtracklayer))
gr <- GenomicRanges::GRanges("Chr1", IRanges::IRanges(seq(1000, 9950, by = 50), width = 50), score = 1)
GenomeInfoDb::seqlengths(gr) <- c(Chr1 = 20000)
export.bw(gr, "{tmp_path}/s.bw")
orig <- Gviz::plotTracks
assignInNamespace("plotTracks", function(trackList, ...) {{
  ht <- Filter(function(t) is(t, "HighlightTrack"), trackList)[[1]]
  writeLines(c(paste(width(ranges(ht)), collapse = ","), paste(ht@dp@pars$col, collapse = ",")),
             "{tmp_path}/probe.txt")
  orig(trackList, ...)
}}, ns = "Gviz")
plotTracks <- get("plotTracks", envir = asNamespace("Gviz"))
""")
    rows = "".join(f"WT{i}\t{tmp_path}/s.bw\tblue\tblue\tblue\tblue\t0\t2\n" for i in range(4))
    (tmp_path / "tracks.txt").write_text(
        "Name\tPath\tBackcolor\tTrackcolor\tFillcolorplus\tFillcolorminus\tYmin\tYmax\n" + rows)
    (tmp_path / "tes.bed").write_text("Chr1\t4000\t6000\tTE1\t0\t+\n")
    (tmp_path / "hs.txt").write_text("5000\n3000\n")      # a small box, then a large one around it
    (tmp_path / "hw.txt").write_text("200\n4000\n")
    (tmp_path / "genes.gff").write_text("")
    runner = tmp_path / "run.R"
    runner.write_text(
        f'source("{probe}")\n'
        f'commandArgs <- function(trailingOnly = FALSE) c("{tmp_path}/tracks.txt", "{tmp_path}/genes.gff", '
        f'"{tmp_path}/tes.bed", "t", "{tmp_path}/out.pdf", "{tmp_path}/hs.txt", "{tmp_path}/hw.txt")\n'
        f'source("{SCRIPT}")\n')
    proc = subprocess.run([RSCRIPT, str(runner)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    widths, colours = (tmp_path / "probe.txt").read_text().split()
    assert widths == "4001,201"      # Gviz keeps one base more than the width given
    assert colours == "#fac0c7,#B7E2FD"
    pdf = (tmp_path / "out.pdf").read_bytes()
    # 4 tracks + half an inch of title, in points
    assert b"/MediaBox [0 0 864 324]" in pdf


@pytest.mark.skipif(RSCRIPT is None, reason="no Rscript with Gviz")
def test_whole_chromosomes_draw_gene_and_te_density(tmp_path):
    """On whole chromosomes the rule writes gene and TE counts per bin
    (arguments 13-14); they are drawn as histograms named Genes and TEs, in
    place of the empty gene and TE rows."""
    probe = tmp_path / "probe.R"
    probe.write_text(f"""
suppressMessages(library(rtracklayer))
gr <- GenomicRanges::GRanges("Chr1", IRanges::IRanges(seq(1, 19951, by = 50), width = 50), score = 1)
GenomeInfoDb::seqlengths(gr) <- c(Chr1 = 20000)
export.bw(gr, "{tmp_path}/s.bw")
orig <- Gviz::plotTracks
assignInNamespace("plotTracks", function(trackList, ...) {{
  kinds <- vapply(trackList, function(t) paste0(class(t)[1], ":", names(t)), "")
  writeLines(kinds, "{tmp_path}/probe.txt")
  orig(trackList, ...)
}}, ns = "Gviz")
plotTracks <- get("plotTracks", envir = asNamespace("Gviz"))
""")
    (tmp_path / "tracks.txt").write_text(
        "Name\tPath\tBackcolor\tTrackcolor\tFillcolorplus\tFillcolorminus\tYmin\tYmax\n"
        f"WT\t{tmp_path}/s.bw\tblue\tblue\tblue\tblue\t0\t2\n")
    (tmp_path / "genes.bedGraph").write_text("Chr1\t0\t10000\t3\nChr1\t10000\t20000\t5\n")
    (tmp_path / "tes.bedGraph").write_text("Chr1\t0\t10000\t7\nChr1\t10000\t20000\t1\n")
    for f in ("genes.gff", "tes.bed", "hs.txt", "hw.txt"):
        (tmp_path / f).write_text("")
    runner = tmp_path / "run.R"
    runner.write_text(
        f'source("{probe}")\n'
        f'commandArgs <- function(trailingOnly = FALSE) c("{tmp_path}/tracks.txt", "{tmp_path}/genes.gff", '
        f'"{tmp_path}/tes.bed", "Chr1", "{tmp_path}/out.pdf", "{tmp_path}/hs.txt", "{tmp_path}/hw.txt", "", '
        f'"black", "grey60", "darkgray", "lightgreen", "{tmp_path}/genes.bedGraph", "{tmp_path}/tes.bedGraph")\n'
        f'source("{SCRIPT}")\n')
    proc = subprocess.run([RSCRIPT, str(runner)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    kinds = (tmp_path / "probe.txt").read_text().split()
    assert kinds[1:3] == ["DataTrack:Genes", "DataTrack:TEs"]


def test_rule_writes_density_on_whole_chromosomes_only():
    rules = (REPO / "workflow" / "rules" / "combined_analysis.smk").read_text()
    prep = rules[rules.index("rule prep_browser_on_region:"):rules.index("rule make_single_loci_browser_plot:")]
    assert "bedtools intersect -a \"$TMPDIR/windows.bed\" -b {input.all_genes} -c > {output.genes_density}" in prep
    assert 'if [[ "{params.target_name}" != "full_chromosomes" ]]; then\n            touch {output.genes_density} {output.tes_density}' in prep
    plot = rules[rules.index("rule make_single_loci_browser_plot:"):rules.index("rule merge_region_browser_plots:")]
    assert '{params.annotation_colours} "{input.genes_density}" "{input.tes_density}"' in plot


def test_intron_chevrons_show_the_strand():
    """The gene models keep shape "smallArrow", whose intron lines carry
    chevrons along the strand, drawn larger than Gviz's defaults and in the
    genes' line colour."""
    text = SCRIPT.read_text()
    for layout in ("full", "collapsed"):
        assert re.search(rf'\t{layout}=list\(shape="smallArrow"', text), layout
    fn = text[text.index("make_gene_track<-function"):]
    fn = fn[:fn.index("\n}\n")]
    for setting in ("col.line=geneline", "lwd=1", "arrowFeatherWidth=5", "arrowFeatherDistance=30"):
        assert setting in fn, setting
