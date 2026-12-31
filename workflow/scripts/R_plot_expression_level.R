#!/usr/bin/env Rscript

library(dplyr)
library(tidyr)
library(ggplot2)
			
args = commandArgs(trailingOnly=TRUE)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "gene_list.R"))

analysisname<-args[1]
refgenome<-args[2]
targetfile<-args[3]
name<-args[4]
output_dir<-args[5]

load(paste0(output_dir,"/RNA/DEG/ReadyToPlot__",analysisname,"__",refgenome,".RData"))

genelist<-read_gene_list(targetfile)

# A gene without counts (its name misspelt, or below the 1 CPM filter) would be an empty page
known<-genelist$GID %in% genextable$GID
if (!any(known)) {
	stop("None of the ", nrow(genelist), " genes of ", targetfile, " is among the expressed genes of ",
	     analysisname, ", such as ", genextable$GID[1], ". Check the gene names.", call. = FALSE)
}
if (!all(known)) {
	message(sum(!known), " of the ", nrow(genelist), " genes of ", targetfile,
	        " are not among the expressed genes and are left out: ",
	        paste(head(genelist$GID[!known], 20), collapse = ", "), if (sum(!known) > 20) ", ...")
	genelist<-genelist[known, , drop = FALSE]
}

if (name == "unique_DEGs") {
	# unique_DEGs lists genes by sample (GID Sample DEG): the first 100 genes
	genes<-head(genelist$GID, 100)
	pdf(paste0(output_dir,"/RNA/plots/plot_expression__",analysisname,"__",refgenome,"__",name,".pdf"), height=8, width=8)
	for (gene in genes) {
		print(plot.Expression(gene, "NoLabel"))
	}
	dev.off()
} else {
	pdf(paste0(output_dir,"/RNA/plots/plot_expression__",analysisname,"__",refgenome,"__",name,".pdf"), height=8, width=8)
	for (i in seq_len(nrow(genelist))) {
		label<-if ( ncol(genelist) >= 2 ) genelist[i,2] else ""
		print(plot.Expression(genelist$GID[i], if ( label == "" ) "NoLabel" else label))
	}
	dev.off()
}