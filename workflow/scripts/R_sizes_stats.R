#!/usr/bin/env Rscript

library(dplyr)
library(tidyr)
library(ggplot2)

args = commandArgs(trailingOnly=TRUE)

statfile<-args[1]
analysisname<-args[2]
zoommin<-args[3]
zoommax<-args[4]
outfile_full<-args[5]
outfile_zoom<-args[6]

summary_stats<-read.delim(statfile, header = TRUE)
summary_stats$Count<-as.numeric(summary_stats$Count)
# Input (prepping_srna_sizes_stats): a BAM used as it is is marked with "*";
# it has all its reads (as trimmed) and the mapped ones, no deduplicated or
# filtered set
if (!"Input" %in% colnames(summary_stats)) summary_stats$Input<-"reads"
prealigned<-any(summary_stats$Input == "pre-aligned BAM", na.rm = TRUE)
summary_stats<-mutate(summary_stats,
                      Sample=paste0(Sample, ifelse(Input == "pre-aligned BAM", " *", ""))) %>%
	select(-Input)
minsize<-min(summary_stats$Size)
maxsize<-max(summary_stats$Size)

tot<-length(unique(summary_stats$Sample))

plot.sRNA.sizes<-function(stattable, sizemin, sizemax) {

	count<-filter(stattable, Size>=sizemin & Size<=sizemax)
	if (nrow(count) == 0) {
		plot.new()
		text(0.5, 0.5, paste0("No reads in size range ", sizemin, "-", sizemax, " nt"),
		     cex=1.5, col="grey50")
		return(invisible(NULL))
	}
	count$Count<-as.numeric(count$Count)
	count<-pivot_wider(count, names_from = Type, values_from = Count)

	# A read set a sample lacks (no deduplication or depletion step, or a
	# BAM used as it is, which has mapped reads only) takes the next one
	# down, row by row: samples of one run may differ.
	for (type in c("trimmed", "deduplicated", "filtered", "mapped")) {
		if (! type %in% colnames(count)) count[[type]]<-NA_real_
	}
	count<-mutate(count, trimmed=coalesce(trimmed, mapped),
	              mapped=coalesce(mapped, 0), trimmed=coalesce(trimmed, 0),
	              deduplicated=coalesce(deduplicated, trimmed),
	              filtered=coalesce(filtered, deduplicated))

	count<-mutate(count, dedup=trimmed-deduplicated, struc=deduplicated-filtered, unmap=filtered-mapped) %>%
		select(-trimmed, -deduplicated, -filtered) %>%
		rename(deduplicated=dedup, structural_variants=struc, unmapped=unmap) %>%
		pivot_longer(cols = c(deduplicated, structural_variants, unmapped, mapped), names_to = "Type", values_to = "Count")
	count$Type<-factor(count$Type, levels=c("deduplicated","structural_variants","unmapped","mapped"))
	count$Sample <- factor(count$Sample, levels = sort(unique(count$Sample)))

	if ( sizemin == 20 && sizemax == 25) {
		breaksarray<-c(20, 21, 22, 23, 24, 25)
	} else {	
		a<-seq(sizemin, sizemax, by = 10)
		breaksarray<-sort(unique(c(a, 21, 24)))
	}

	plot <- ggplot(count, aes(Size, Count, fill=Type)) +
				geom_bar(stat="identity", position="stack", color="black", linewidth=0.01) +
				facet_wrap(~Sample, ncol=1, scales="free_y") +
				scale_fill_manual(values = c("deduplicated"="grey","structural_variants"="purple","unmapped"="blue","mapped"="darkgreen")) +
				labs(y="Counts", x="Sizes", fill="",
				     caption=if (prealigned) "* pre-aligned sample: its BAM is used as it is (no trimming, deduplication or depletion step to show)" else NULL) +
				scale_x_continuous(breaks = breaksarray) +
				theme(axis.title.y=element_text(size=15), 
					axis.title.x=element_text(size=15),
					axis.text.x=element_text(size=10),
					panel.grid.major.y = element_line(colour="lightgrey"), 
					panel.grid.minor.y = element_blank(),
					panel.grid.major.x = element_line(colour="lightgrey",linewidth=0.1),
					panel.background = element_rect(fill = "white", colour = "black"),
					strip.background = element_rect(fill = 'white', colour = 'black'),
					legend.key=element_blank())
	plot
}  

pdf(outfile_full, height=tot*2, width=12)
plot.sRNA.sizes(summary_stats, minsize, maxsize)
dev.off()

pdf(outfile_zoom, height=tot*2, width=12)
plot.sRNA.sizes(summary_stats, zoommin, zoommax)
dev.off()
