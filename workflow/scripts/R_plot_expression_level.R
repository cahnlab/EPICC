#!/usr/bin/env Rscript

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
			
args = commandArgs(trailingOnly=TRUE)

analysisname<-args[1]
refgenome<-args[2]
targetfile<-args[3]
name<-args[4]
output_dir<-args[5]

load(paste0(output_dir,"/RNA/DEG/ReadyToPlot__",analysisname,"__",refgenome,".RData"))

genelist<-read.delim(targetfile, header = FALSE)

if (name == "unique_DEGs") {
	# unique_DEGs lists genes by sample under a header (GID Sample DEG): the
	# first 100 genes, the header not counted among them
	genes<-head(genelist[genelist[,1] != "GID", 1], 100)
	pdf(paste0(output_dir,"/RNA/plots/plot_expression__",analysisname,"__",refgenome,"__",name,".pdf"), height=8, width=8)
	for (gene in genes) {
		print(plot.Expression(gene, "NoLabel"))
	}
	dev.off()
} else {
	pdf(paste0(output_dir,"/RNA/plots/plot_expression__",analysisname,"__",refgenome,"__",name,".pdf"), height=8, width=8)
	for (i in seq_len(nrow(genelist))) {
		gene<-genelist[i,1]
		if ( gene != "GID" ) {
			label <- if (ncol(genelist) >= 2) genelist[i,2] else "NoLabel"
			print(plot.Expression(gene, label))
		}
	}
	dev.off()
}