#!/usr/bin/env Rscript

library(limma)
library(edgeR)
library(dplyr)
library(tidyr)
library(gplots)

args = commandArgs(trailingOnly=TRUE)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "deg_common.R"))

# A gene ID is text as it is written: NA, 007 or one with a quote in it
genecount<-read.delim(args[1], header = TRUE, row.names = "GID", check.names = FALSE, quote = "",
                      colClasses = c(GID = "character"), na.strings = character(0))
genecount<-genecount[!grepl("^N_", rownames(genecount)), , drop = FALSE]

targets<-deg_read_targets(args[2])
genecount<-deg_counts(genecount, targets)

filtered<-deg_filter(genecount, "genes")

samples<-as.factor(targets$Sample)
reps<-as.factor(targets$Replicate)
genotypes<-unique(samples)

color_samples<-deg_sample_colors(targets$Color)

analysisname<-args[3]

refgenome<-args[4]

# The genes featureCounts counted (prep_files_for_DEGs): GID Chr Start Stop
# Strand Length, so every counted gene has its coordinates.
ref_genes<-read.delim(args[5], header = TRUE, check.names = FALSE, quote = "",
                      colClasses = c(GID = "character", Chr = "character", Strand = "character"),
                      na.strings = character(0)) %>%
  select(GID, Chr, Start, Stop, Strand)

output_dir<-args[6]

# Test and cutoffs from deg_options (args 7-10: test fdr min_log2fc prior_count)
deg<-deg_settings_from_args(args, 7)
cat(paste0("Calling DEGs with ", deg_describe(deg), "\n"))

# Drawn from two DEGs on: those of an earlier run would stay without
heatmap_pdf<-function(value) paste0(output_dir,"/combined/plots/Heatmap_RNAseq_",value,"__",analysisname,"__",refgenome,".pdf")
unlink(heatmap_pdf(c("cpm","zscore")), expand=FALSE)

#### The object the expression of any gene is plotted from (plot_expression_levels)

plot.Expression <- function(gene, label) {
  
	dataline<-filter(genextable, GID==gene) %>% 
		pivot_longer(cols = -GID, names_to="Replicate", values_to="CountPerMillion")
  
	dataline<-merge(dataline, targets, by=c("Replicate")) %>%
			merge(uniqueDEGs, by=c("GID","Sample"), all.x = TRUE)
  
	dataline$Sample<-as.factor(dataline$Sample)
	dataline$CountPerMillion<-as.numeric(dataline$CountPerMillion)
	dataline<-group_by(dataline, Sample) %>% 
			mutate(Average = mean(CountPerMillion))
	dataline$Average[is.na(dataline$Average)]<-as.numeric(0)
	dataline$DEG<-as.factor(dataline$DEG)
	if ( label == "NoLabel" ) {
		plottitle<-paste0(gene)
	} else { 
		plottitle<-paste0(label," (",gene,")")
	}
  
	plot<-ggplot(dataline, aes(Sample,DEG)) + 
			geom_col(position="dodge", aes(y=Average, fill=DEG)) + 
			scale_fill_manual(values = c("0"="grey", "UP"="pink", "DOWN"="lightblue"),
							labels=c("0"="No", "UP"="Up", "DOWN"="Down")) +
			geom_point(aes(y=CountPerMillion), size=2, shape=3) + 
			labs(title = plottitle, y="cpm") + 
			theme(axis.title.y=element_text(size=10), axis.title.x=element_blank(),
				plot.title=element_text(size=15), 
				axis.text.x=element_text(size=10, angle = 90),
				panel.grid.major.y = element_blank(), 
				panel.grid.minor.y = element_blank(),
				panel.grid.major.x = element_blank(),
				panel.background = element_rect(fill = "white", colour = "black"))
	plot  
}

save_expression <- function(y, uniqueDEGs) {
	norm<-cpm(y, normalized.lib.size=T)
	genextable<-data.frame(norm, stringsAsFactors = FALSE, check.names = FALSE)
	genextable<-mutate(genextable, GID=row.names(genextable))
	save(plot.Expression,genextable,targets,uniqueDEGs, file = paste0(output_dir,"/RNA/DEG/ReadyToPlot__",analysisname,"__",refgenome,".RData"))
}

unique_txt<-paste0(output_dir,"/RNA/DEG/unique_DEGs__",analysisname,"__",refgenome,".txt")

# EdgeR analysis

y<-DGEList(counts=filtered, group = samples)
y<-calcNormFactors(y)

deg_mds_pages(y, paste0(output_dir,"/combined/plots/MDS_RNAseq_",analysisname,"_",refgenome,".pdf"), color_samples, reps, "gene")

bcv_pdf<-paste0(output_dir,"/combined/plots/BCV_RNAseq_",analysisname,"_",refgenome,".pdf")
summary_txt<-paste0(output_dir,"/RNA/DEG/summary_DEG_stats__",analysisname,"__",refgenome,".txt")

if (!deg_comparable(samples, "genes")) {
  deg_clear(c(bcv_pdf, summary_txt), paste0(output_dir,"/RNA/",c("DEG","DEG","plots")),
            paste0(c("DEG_","FC_","Volcano__"),analysisname,"__",refgenome,"__"))
  uniqueDEGs<-data.frame(GID=character(), Sample=character(), DEG=character())
  write.table(uniqueDEGs,unique_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
  save_expression(y, uniqueDEGs)
  quit(save="no")
}
prep<-deg_prepare(y, samples, deg)
y<-prep$y

pdf(bcv_pdf,10,8)
plotBCV(y)
dev.off()

#### For every pair of samples: fold changes for all genes, the DEGs among them, and a volcano plot

dir.create(paste0(output_dir,"/RNA/plots"), recursive=TRUE, showWarnings=FALSE)
allDEG<-data.frame()
for (i in seq_len(length(genotypes)-1)) {
  sample1<-genotypes[i]
  for (j in (i+1):length(genotypes)) {
	sample2<-genotypes[j]
	pair<-deg_pair_table(prep, sample1, sample2)
	calls<-deg_calls(pair, deg)
	pdf(paste0(output_dir,"/RNA/plots/Volcano__",analysisname,"__",refgenome,"__",sample1,"_vs_",sample2,".pdf"),6,6.5)
	print(deg_volcano(prep, pair, calls, sample1, sample2, "genes"))
	dev.off()
	pair$GID<-rownames(pair)
	pair$Sample<-paste0(sample1,"_vs_",sample2)
	FCtable<-merge(ref_genes,pair,by=c("GID")) %>%
		select(Chr,Start,Stop,GID,logFC,Strand,logCPM,PValue,FDR,Sample) %>%
		arrange(Chr,Start)
	write.table(FCtable,paste0(output_dir,"/RNA/DEG/FC_",analysisname,"__",refgenome,"__",sample1,"_vs_",sample2,".txt"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
	pair$DEG<-calls
	DEGtable<-merge(ref_genes,pair[pair$DEG != "No",],by=c("GID")) %>%
		mutate(DEG=as.factor(DEG)) %>%
		select(Chr,Start,Stop,GID,logFC,Strand,logCPM,PValue,FDR,Sample,DEG) %>%
		arrange(DEG,Chr,Start)
	write.table(DEGtable,paste0(output_dir,"/RNA/DEG/DEG_",analysisname,"__",refgenome,"__",sample1,"_vs_",sample2,".txt"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
	temptable<-mutate(DEGtable, firstsample = sample1, secondsample = sample2) %>%
				select(GID, DEG, firstsample, secondsample)
	allDEG<-rbind(allDEG,temptable)
  }
}

#### To create a table of DEGs unique to each sample

uniqueUP<-data.frame()
uniqueDOWN<-data.frame()
for (sample1 in genotypes) {
	tempUP<-filter(allDEG, (DEG=="UP" & firstsample==sample1) | (DEG=="DOWN" & secondsample==sample1)) %>%
			mutate(Sample=sample1) %>%
			select(GID, Sample)
	uniqueUP<-rbind(uniqueUP, tempUP)
	tempDOWN<-filter(allDEG, (DEG=="UP" & secondsample==sample1) | (DEG=="DOWN" & firstsample==sample1)) %>%
			mutate(Sample=sample1) %>%
			select(GID, Sample)
	uniqueDOWN<-rbind(uniqueDOWN, tempDOWN)
}

uniqueUP<-unique(uniqueUP) %>%
		group_by(GID) %>%
		filter(n() == 1) %>%
		ungroup() %>%
		mutate(DEG="UP")

uniqueDOWN<-unique(uniqueDOWN) %>%
		group_by(GID) %>%
		filter(n() == 1) %>%
		ungroup() %>%
		mutate(DEG="DOWN")

uniqueDEGs<-rbind(uniqueUP, uniqueDOWN) %>%
			arrange(Sample)

write.table(uniqueDEGs,unique_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)

#### To create a summary table of number of DEGs

stat_table<-group_by(allDEG, firstsample, secondsample, DEG) %>%
			summarize(Nb=n())
	
for (sample1 in genotypes) {
	nunique<-filter(uniqueDEGs, Sample == sample1) %>%
		mutate(secondsample="Unique") %>%
		select(firstsample=Sample, secondsample, DEG) %>%
		group_by(firstsample, secondsample, DEG) %>%
		summarize(Nb=n())
	
	stat_table<-rbind(stat_table, nunique)
}

write.table(stat_table,summary_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)

#### To create heatmaps over all DEGs (by count per million and z-score)

keepDEG<-unique(allDEG$GID)

if (length(keepDEG) >= 2) {
	logcounts<-cpm(y, log=TRUE)
	lcpm<-logcounts[keepDEG,]

	pdf(heatmap_pdf("cpm"),10,15)
	heatmap.2(lcpm,trace="none",ColSideColors = color_samples,
			main=paste0("Differentially expressed genes in ",refgenome," from ",analysisname),
			margins=c(12,2),cexCol=1, labRow = "", col="bluered", srtCol=45,
			lwid=c(1,5),lhei=c(0.5,5,0.1), key.title = "", key.xlab = "log(cpm)")
	dev.off()

	pdf(heatmap_pdf("zscore"),10,15)
	heatmap.2(lcpm,trace="none",ColSideColors = color_samples,
			main=paste0("Differentially expressed genes in ",refgenome," from ",analysisname),
			margins=c(12,2),cexCol=1, labRow = "", col="bluered", srtCol=45, scale="row",
			lwid=c(1,5),lhei=c(0.5,5,0.1), key.title = "")
	dev.off()
}

save_expression(y, uniqueDEGs)
