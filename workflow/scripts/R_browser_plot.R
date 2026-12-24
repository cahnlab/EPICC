#!/usr/bin/env Rscript

library(Gviz)
library(GenomicFeatures)
library(rtracklayer)
library(txdbmaker)

# Before any track is made: with Gviz's default (TRUE) a track renames its
# chromosomes UCSC-style when it is built -- Chr1 becomes chr1, and names like
# I, scaffold_1 or NC_064034.1 are refused. Set only before plotting, every
# track made earlier (the extra BED tracks, #116) sat on a chromosome the plot
# never shows, and was drawn empty.
options(ucscChromosomeNames=FALSE)

args = commandArgs(trailingOnly=TRUE)
# 1 track table, 2 genes GFF, 3 TEs BED, 4 title, 5 output PDF,
# 6 highlight starts, 7 highlight widths (both may be empty files),
# 8 extra-track table (Label/Color/Path, one row per BED track; may be empty),
# 9-12 outline and fill of the genes track, then of the TEs track
# (browser_colors), 13-14 gene and TE counts per bin (bedGraph; written for
# whole chromosomes, empty otherwise), drawn in place of the gene and TE models

nonempty_path<-function(p) { file.exists(p) && file.info(p)$size > 0 }
nonempty<-function(i) { length(args) >= i && nonempty_path(args[i]) }

# A track may be named NA, 01 or T: that is its name, not a missing value, a
# number or a logical.
filenames<-read.delim(args[1], header=TRUE, na.strings=character(0), colClasses=c(Name="character"))
if ( nonempty(2) ) {
	genes<-txdbmaker::makeTxDbFromGFF(args[2], format="gff")
} else {
	genes<-c()
}

tes<-import(args[3], format="bed")

plotname<-args[4]
pdfname<-args[5]

tot<-nrow(filenames)

geneline<-args[9]
genefill<-args[10]
teline<-args[11]
tefill<-args[12]

# The first highlighted region is blue, every further one red.
htcol<-c()
htcol2<-c()
if ( nonempty(6) ) {
	htstart<-read.delim(args[6], header=FALSE)[[1]]
	htwidth<-read.delim(args[7], header=FALSE)[[1]]
	if ( length(htstart) != length(htwidth) ) {
		stop("Highlight starts (", length(htstart), ") and widths (", length(htwidth), ") differ in number")
	}
	first<-seq_along(htstart) == 1
	htcol<-ifelse(first, "#B7E2FD", "#fac0c7")
	htcol2<-ifelse(first, "#F6FBFE", "#fffafa")
	# Gviz draws the boxes in the order given, each fill over the ones before:
	# the widest go first, so a box inside a larger one stays visible. Each
	# keeps its colour, the first region of the file still blue.
	drawn<-order(-htwidth, seq_along(htwidth))
	htstart<-htstart[drawn]
	htwidth<-htwidth[drawn]
	htcol<-htcol[drawn]
	htcol2<-htcol2[drawn]
}

# User BED files (browser_extra_tracks), each drawn as one annotation row
# below the TEs.
extratracks<-list()
if ( nonempty(8) ) {
	extras<-read.delim(args[8], header=TRUE, colClasses="character", quote="", comment.char="", na.strings=character(0))
	for ( i in seq_len(nrow(extras)) ) {
		features<-if ( nonempty_path(extras$Path[i]) ) import(extras$Path[i], format="bed") else GRanges()
		extratracks[[i]]<-AnnotationTrack(features, name=extras$Label[i], stacking="dense", fill=extras$Color[i], col=extras$Color[i], shape="box", rotation.title=0, cex.title=0.5, lwd=0.1, fontsize=12, fontcolor.title="black")
	}
}


tracksize<-c(1,1,0.5,rep(0.5,length(extratracks)))
tracklist<-list()
for ( i in c(1:tot) ) {
	label<-filenames$Name[i]
	path<-filenames$Path[i]
	backcolor<-filenames$Backcolor[i]
	trackcolor<-filenames$Trackcolor[i]
	fillcolorplus<-filenames$Fillcolorplus[i]
	fillcolorminus<-filenames$Fillcolorminus[i]
	ymin<-filenames$Ymin[i]
	ymax<-filenames$Ymax[i]
	ymintick<-sign(ymin)*((floor(abs(ymin)*100)/100))
	ymaxtick<-sign(ymax)*((floor(abs(ymax)*100)/100))
	tracksize<-c(tracksize,1)
	print(paste0("Importing bw for ",label))
	bw<-import(path)
	print(paste0("Creating track for ",label))
	lab<-gsub("_", "\n", label)
	track<-DataTrack(bw, type="polygon", baseline=0, name=lab, background.title = backcolor, col=trackcolor, fill.mountain=c(fillcolorminus,fillcolorplus), col.baseline="grey50", ylim=c(ymin,ymax), yTicksAt=c(ymintick,ymaxtick), cex.title=0.5, lwd=0.01, fontsize=12, fontcolor.title="black", col.axis="black", cex.axis=0.5)
	tracklist<-append(tracklist, track)
}

axistrack<-GenomeAxisTrack(scale=0.1, labelPos="above")
tetrack<-AnnotationTrack(tes, name="TEs", stacking = "dense", col = teline, fill = tefill, shape="box", rotation.title=0, cex.title=0.5, lwd=0.1, fontsize=12, fontcolor.title="black")

# Whole chromosomes: the number of genes and of TEs per bin, as histograms in
# the annotation tracks' colours, instead of thousands of models.
density_track<-function(path, name, line, fill) {
	DataTrack(import(path, format="bedGraph"), type="histogram", name=name, col.histogram=line, fill.histogram=fill,
	          rotation.title=0, cex.title=0.5, fontsize=12, fontcolor.title="black", col.axis="black", cex.axis=0.5)
}
genedensity<-if ( nonempty(13) ) density_track(args[13], "Genes", geneline, genefill) else NULL
if ( nonempty(14) ) tetrack<-density_track(args[14], "TEs", teline, tefill)

# Gene track layouts, most detailed first. Gviz refuses to draw a squished
# track whose rows don't fit the space it gets ("Too many stacks to draw"),
# which happens on gene-dense or wide regions (issue #98). Each fallback trades
# detail for rows: "meta" collapses every gene's transcripts onto one model so
# overlapping isoforms stop adding rows, and is labelled with its gene ID
# rather than one arbitrary transcript ID; the last layout
# draws all genes on a single row without names, which always fits.
gene_layouts<-list(
	full=list(shape="smallArrow", collapseTranscripts=FALSE, showId=TRUE, stacking="squish"),
	collapsed=list(shape="smallArrow", collapseTranscripts="meta", showId=TRUE, transcriptAnnotation="gene", stacking="squish"),
	dense=list(shape="box", collapseTranscripts=TRUE, showId=FALSE, stacking="dense")
)

TITLE_INCHES<-0.5

# The intron lines carry chevrons pointing along the gene's strand (Gviz's
# "feathers", drawn with shape "smallArrow"). Gviz's defaults made them hard to
# see: 3 px long, every 20 px, in dark grey on a hairline. They are drawn in
# the genes' line colour, 5 px long every 30 px, on a line of width 1.
make_gene_track<-function(layout) {
	do.call(GeneRegionTrack, c(list(genes, name="Genes", col=geneline, fill=genefill, col.line=geneline, rotation.title=0, cex.title=0.5,
	                                lwd=1, arrowFeatherWidth=5, arrowFeatherDistance=30, fontsize=12, fontcolor.title="black"), layout))
}

draw_browser<-function(genetrack) {
	if ( length(htcol) > 0 ) {
		httrack <- HighlightTrack(trackList=tracklist, start=htstart, width=htwidth, col=htcol, fill=htcol2)
		tracks<-c(list(axistrack, genetrack, tetrack), extratracks, list(httrack))
	} else {
		tracks<-c(list(axistrack, genetrack, tetrack), extratracks, tracklist)
	}
	# Extra annotation rows get half an inch each so they don't squeeze the
	# data tracks, and the title a strip of TITLE_INCHES above them: plotTracks'
	# own main= takes the top tenth of the page whatever its height, a blank
	# band of several inches over a tall browser.
	pdf(pdfname, width = 12, height = tot + 0.5*length(extratracks) + TITLE_INCHES)
	# Close the device whether or not plotTracks succeeds, so a failed attempt
	# leaves no half-written page behind for the next layout to append to.
	on.exit(dev.off())
	grid::grid.newpage()
	grid::pushViewport(grid::viewport(y = 1, height = grid::unit(TITLE_INCHES, "inches"), just = "top"))
	grid::grid.text(plotname, gp = grid::gpar(fontface = 2))
	grid::popViewport()
	grid::pushViewport(grid::viewport(y = 0, height = grid::unit(1, "npc") - grid::unit(TITLE_INCHES, "inches"),
	                                  just = "bottom"))
	plotTracks(tracks, sizes=tracksize, add=TRUE)
	grid::popViewport()
}

if ( !is.null(genedensity) ) {
	draw_browser(genedensity)
	drawn<-TRUE
} else for ( layout_name in names(gene_layouts) ) {
	drawn<-tryCatch({
		draw_browser(make_gene_track(gene_layouts[[layout_name]]))
		TRUE
	}, error=function(e) {
		if ( !grepl("Too many stacks", conditionMessage(e)) ) stop(e)
		print(paste0("Gene track does not fit with the '", layout_name, "' layout, trying a more compact one"))
		FALSE
	})
	if ( drawn ) {
		print(paste0("Gene track drawn with the '", layout_name, "' layout"))
		break
	}
}
if ( !drawn ) stop("Gene track does not fit even with the dense layout")





