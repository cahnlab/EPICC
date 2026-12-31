#!/usr/bin/env Rscript

library(limma)
library(edgeR)
library(dplyr)
library(gplots)

args = commandArgs(trailingOnly=TRUE)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "deg_common.R"))

# A region's name is text as it is written, NA and 007 included
genecount<-read.delim(args[1], header = TRUE, row.names = "Name", check.names = FALSE, quote = "",
                      colClasses = c(Name = "character"), na.strings = character(0))
targets<-deg_read_targets(args[2])
genecount<-deg_counts(genecount, targets)

# How the libraries are scaled to each other (srna_deg_options.normalization):
# by TMM factors on the counts, or by all the mapped reads of each library
# (Mapped_reads of the samples table). The counts stay raw either way.
normalization<-args[13]
if (!normalization %in% c("tmm", "mapped_reads")) stop("unknown normalization: ", normalization)
lib_size<-NULL
if (normalization == "mapped_reads") {
	lib_size<-targets$Mapped_reads
	if (is.null(lib_size)) stop("no Mapped_reads column in ", args[2])
}
filtered<-deg_filter(genecount, "regions", lib_size)

samples<-as.factor(targets$Sample)
reps<-as.factor(targets$Replicate)
genotypes<-unique(samples)

color_samples<-deg_sample_colors(targets$Color)

analysisname<-args[3]
refgenome<-args[4]
targetname<-args[5]
filename<-args[6]
output_dir<-args[7]
genome_dir<-args[8]

# Test and cutoffs from srna_deg_options (args 9-12: test fdr min_log2fc prior_count; 13: normalization)
deg<-deg_settings_from_args(args, 9)
cat(paste0("Calling differential sRNA clusters with ", deg_describe(deg), ", libraries scaled by ",
           c(tmm = "TMM", mapped_reads = "their mapped reads")[[normalization]], "\n"))

# Written only when there is something to show: those of an earlier run would
# stay without
cluster_dir<-paste0(output_dir,"/sRNA/clusters/",analysisname,"__",refgenome,"__on_",targetname)
unique_txt<-paste0(cluster_dir,"/unique_DEGs.txt")
heatmap_pdf<-function(value) paste0(output_dir,"/combined/plots/Heatmap_sRNA_",value,"__",analysisname,"__",refgenome,"__on_",targetname,".pdf")
unlink(c(unique_txt, heatmap_pdf(c("cpm","zscore"))), expand=FALSE)

# The prepared TE file is <G>__TE_file.bed, or <G>__TE_file_<tag>.bed for an
# alternative annotation (epicc --te-file); both are headerless BED6.
is_te_file <- dirname(filename) == paste0(genome_dir,"/",refgenome) &&
	startsWith(basename(filename), paste0(refgenome,"__TE_file")) &&
	grepl("^__TE_file(_[A-Za-z0-9_-]+)?\\.bed$", substring(basename(filename), nchar(refgenome) + 1))
if ( is_te_file || filename %in% c(paste0(output_dir,"/combined/bedfiles/",refgenome,"__all_genes.bed"), paste0(output_dir,"/combined/bedfiles/",refgenome,"__protein_coding_genes.bed")) ) {
	region_file<-read.delim(filename, header = FALSE, quote = "", na.strings = character(0), col.names = c("Chr","Start","Stop","Name","Value","Strand"),
	                        colClasses = c(Chr = "character", Name = "character"))
} else {
	# ShortStack's Results.txt, whose columns are copied as they are
	region_file<-read.delim(filename, header = TRUE, quote = "", na.strings = character(0), colClasses = "character")
}

# EdgeR analysis

y<-DGEList(counts=filtered, group = samples, lib.size = lib_size)
if (normalization == "tmm") y<-calcNormFactors(y)

deg_mds_pages(y, paste0(output_dir,"/combined/plots/MDS_sRNA_",analysisname,"_",refgenome,"__on_",targetname,".pdf"), color_samples, reps, "region")

bcv_pdf<-paste0(output_dir,"/combined/plots/BCV_sRNA_",analysisname,"_",refgenome,"__on_",targetname,".pdf")
summary_txt<-paste0(output_dir,"/sRNA/reports/summary_DEG_stats__",analysisname,"__",refgenome,"__on_",targetname,".txt")

if (!deg_comparable(samples, "clusters")) quit(save="no")
prep<-deg_prepare(y, samples, deg)
y<-prep$y

pdf(bcv_pdf,10,8)
plotBCV(y)
dev.off()

#### For every pair of samples: fold changes for all clusters, the differential ones among them, and a volcano plot

dir.create(paste0(output_dir,"/sRNA/plots"), recursive=TRUE, showWarnings=FALSE)
allDEG<-data.frame()
for (i in seq_len(length(genotypes)-1)) {
  sample1<-genotypes[i]
  for (j in (i+1):length(genotypes)) {
	sample2<-genotypes[j]
	pair<-deg_pair_table(prep, sample1, sample2)
	calls<-deg_calls(pair, deg)
	if ( nrow(pair) > 0 ) {
		pdf(paste0(output_dir,"/sRNA/plots/Volcano__",analysisname,"__",refgenome,"__on_",targetname,"__",sample1,"_vs_",sample2,".pdf"),6,6.5)
		print(deg_volcano(prep, pair, calls, sample1, sample2, "clusters"))
		dev.off()
	}
	pair$Name<-rownames(pair)
	FCtable<-mutate(pair, Sample=paste0(sample1,"_vs_",sample2))
	if ( nrow(FCtable) > 0 ) {
		FCtable<-merge(region_file,FCtable,by=c("Name"))
		write.table(FCtable,paste0(cluster_dir,"/FC_",sample1,"_vs_",sample2,".txt"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
	}
	# Written for every pair, header only when no cluster is called, as the
	# RNA-seq DEG tables are: a missing file would read as a failed step.
	DEGtable<-mutate(pair[calls != "No",], DEG=as.factor(calls[calls != "No"]), Sample=paste0(sample1,"_vs_",sample2))
	DEGtable<-merge(region_file,DEGtable,by=c("Name"))
	write.table(DEGtable,paste0(cluster_dir,"/DEG_",sample1,"_vs_",sample2,".txt"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
	if ( nrow(DEGtable) > 0 ) {
		temptable<-mutate(DEGtable, firstsample = sample1, secondsample = sample2) %>%
					select(Name, DEG, firstsample, secondsample)
		allDEG<-rbind(allDEG,temptable)
	}
  }
}

#### To create a table of DEGs unique to each sample

uniqueUP<-data.frame()
uniqueDOWN<-data.frame()
if ( nrow(allDEG) > 0 ) {
	for (sample1 in genotypes) {
		tempUP<-filter(allDEG, (DEG=="UP" & firstsample==sample1) | (DEG=="DOWN" & secondsample==sample1)) %>%
				mutate(Sample=sample1) %>%
				select(Name, Sample)
		if ( nrow(tempUP) > 0 ) {
			uniqueUP<-rbind(uniqueUP, tempUP)
		}
		tempDOWN<-filter(allDEG, (DEG=="UP" & secondsample==sample1) | (DEG=="DOWN" & firstsample==sample1)) %>%
				mutate(Sample=sample1) %>%
				select(Name, Sample)
		if ( nrow(tempDOWN) > 0 ) {
			uniqueDOWN<-rbind(uniqueDOWN, tempDOWN)
		}
	}
}

if ( nrow(uniqueUP) > 0 ) {
	uniqueUP<-unique(uniqueUP) %>%
			group_by(Name) %>%
			filter(n() == 1) %>%
			ungroup() %>%
			mutate(DEG="UP")
}

if ( nrow(uniqueDOWN) > 0 ) {
	uniqueDOWN<-unique(uniqueDOWN) %>%
			group_by(Name) %>%
			filter(n() == 1) %>%
			ungroup() %>%
			mutate(DEG="DOWN")
}

uniqueDEGs<-data.frame()
if ( nrow(uniqueUP) > 0 && nrow(uniqueDOWN) > 0 ) {
	uniqueDEGs<-rbind(uniqueUP, uniqueDOWN) %>%
				arrange(Sample)
	write.table(uniqueDEGs,unique_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
} else if ( nrow(uniqueUP) > 0 ) {
	uniqueDEGs<-uniqueUP
	write.table(uniqueDEGs,unique_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
} else if ( nrow(uniqueDOWN) > 0 ) {
	uniqueDEGs<-uniqueDOWN
	write.table(uniqueDEGs,unique_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
}

#### To create a summary table of number of DEGs (header only without any)

stat_table<-data.frame(firstsample=character(), secondsample=character(), DEG=character(), Nb=integer())
if ( nrow(allDEG) > 0 ) {
	stat_table<-group_by(allDEG, firstsample, secondsample, DEG) %>%
				summarize(Nb=n())
	if ( nrow(uniqueDEGs) > 0 ) {
		for (sample1 in genotypes) {
			nunique<-filter(uniqueDEGs, Sample == sample1) %>%
				mutate(secondsample="Unique") %>%
				select(firstsample=Sample, secondsample, DEG) %>%
				group_by(firstsample, secondsample, DEG) %>%
				summarize(Nb=n())
			if ( nrow(nunique) > 0 ) {
				stat_table<-rbind(stat_table, nunique)
			}
		}
	}
}
dir.create(paste0(output_dir,"/sRNA/reports"), recursive=TRUE, showWarnings=FALSE)
write.table(stat_table,summary_txt,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)

#### To create heatmaps over all DEGs (by count per million and z-score)

if ( nrow(allDEG) > 0 ) {
	keepDEG<-unique(allDEG$Name)

	if (length(keepDEG) >= 2) {
		logcounts<-cpm(y, log=TRUE)
		lcpm<-logcounts[keepDEG,]

		pdf(heatmap_pdf("cpm"),10,15)
		heatmap.2(lcpm,trace="none",ColSideColors = color_samples,
				main=paste0("Differential sRNA in ",refgenome," from ",analysisname," mapping to ",targetname),
				margins=c(12,2),cexCol=1, labRow = "", col="bluered", srtCol=45,
				lwid=c(1,5),lhei=c(0.5,5,0.1), key.title = "", key.xlab = "log(cpm)")
		dev.off()

		pdf(heatmap_pdf("zscore"),10,15)
		heatmap.2(lcpm,trace="none",ColSideColors = color_samples,
				main=paste0("Differential sRNA in ",refgenome," from ",analysisname," mapping to ",targetname),
				margins=c(12,2),cexCol=1, labRow = "", col="bluered", srtCol=45, scale="row",
				lwid=c(1,5),lhei=c(0.5,5,0.1), key.title = "")
		dev.off()
	}
}
