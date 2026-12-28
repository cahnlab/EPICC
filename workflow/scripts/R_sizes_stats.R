#!/usr/bin/env Rscript

library(dplyr)
library(tidyr)
library(ggplot2)

args = commandArgs(trailingOnly=TRUE)

statfile<-args[1]
analysisname<-args[2]
zoommin<-as.numeric(args[3])
zoommax<-as.numeric(args[4])
outfile_full<-args[5]
outfile_zoom<-args[6]

summary_stats<-read.delim(statfile, header = TRUE)
summary_stats$Count<-as.numeric(summary_stats$Count)
# Input (prepping_srna_sizes_stats): a BAM used as it is is marked with "*";
# it has all its reads (as trimmed) and the mapped ones, no deduplicated or
# filtered set
prealigned<-any(summary_stats$Input == "pre-aligned BAM", na.rm = TRUE)
summary_stats<-mutate(summary_stats,
                      Sample=paste0(Sample, ifelse(Input == "pre-aligned BAM", " *", ""))) %>%
	select(-Input)
minsize<-min(summary_stats$Size)
maxsize<-max(summary_stats$Size)

tot<-length(unique(summary_stats$Sample))

# The stacked read sets of each size, the reads one step removed stacked on
# the ones it kept: deduplicated, structural RNAs, unmapped, mapped. With
# `cpm`, per million of the sample's trimmed reads, all sizes (its library), so
# samples of different depths compare.
size_counts<-function(stattable, sizemin, sizemax, cpm = FALSE) {
	library_size<-stattable %>%
		filter(Type %in% c("trimmed", "mapped")) %>%
		group_by(Sample, Type) %>% summarize(n = sum(Count), .groups = "drop") %>%
		pivot_wider(names_from = Type, values_from = n) %>%
		mutate(total = if ("trimmed" %in% names(.)) coalesce(trimmed, mapped) else mapped) %>%
		select(Sample, total)
	count<-filter(stattable, Size>=sizemin & Size<=sizemax)
	count$Count<-as.numeric(count$Count)
	count<-pivot_wider(count, names_from = Type, values_from = Count)

	# A read set a sample lacks (no deduplication or depletion step, or a BAM
	# used as it is) takes the next one down, row by row: samples of one run may
	# differ.
	for (type in c("trimmed", "deduplicated", "filtered", "mapped")) {
		if (! type %in% colnames(count)) count[[type]]<-NA_real_
	}
	count<-mutate(count, trimmed=coalesce(trimmed, mapped),
	              mapped=coalesce(mapped, 0), trimmed=coalesce(trimmed, 0),
	              deduplicated=coalesce(deduplicated, trimmed),
	              filtered=coalesce(filtered, deduplicated))

	count<-mutate(count, dedup=trimmed-deduplicated, struc=deduplicated-filtered, unmap=filtered-mapped) %>%
		select(-trimmed, -deduplicated, -filtered) %>%
		rename(deduplicated=dedup, structural_RNAs=struc, unmapped=unmap) %>%
		pivot_longer(cols = c(deduplicated, structural_RNAs, unmapped, mapped), names_to = "Type", values_to = "Count")
	count$Type<-factor(count$Type, levels=c("deduplicated","structural_RNAs","unmapped","mapped"))
	count$Sample <- factor(count$Sample, levels = sort(unique(count$Sample)))
	if (cpm) {
		count<-left_join(count, library_size, by = "Sample") %>%
			mutate(Count = ifelse(total > 0, Count / total * 1e6, 0)) %>%
			select(-total)
	}
	count
}

size_breaks<-function(sizemin, sizemax) {
	if ( sizemin == 20 && sizemax == 25) {
		return(c(20, 21, 22, 23, 24, 25))
	}
	a<-seq(sizemin, sizemax, by = 10)
	sort(unique(c(a, 21, 24)))
}

no_reads_page<-function(sizemin, sizemax) {
	plot.new()
	text(0.5, 0.5, paste0("No reads in size range ", sizemin, "-", sizemax, " nt"),
	     cex=1.5, col="grey50")
	invisible(NULL)
}

size_fill<-scale_fill_manual(values = c("deduplicated"="grey","structural_RNAs"="purple","unmapped"="blue","mapped"="darkgreen"))
size_caption<-function() if (prealigned) "* pre-aligned sample: its BAM is used as it is (no trimming, deduplication or depletion step to show)" else NULL
size_theme<-theme(axis.title.y=element_text(size=15),
                  axis.title.x=element_text(size=15),
                  axis.text.x=element_text(size=10),
                  panel.grid.major.y = element_line(colour="lightgrey"),
                  panel.grid.minor.y = element_blank(),
                  panel.grid.major.x = element_line(colour="lightgrey",linewidth=0.1),
                  panel.background = element_rect(fill = "white", colour = "black"),
                  strip.background = element_rect(fill = 'white', colour = 'black'),
                  legend.key=element_blank())

# Every size of every sample, one sample under the other, in reads.
plot.sRNA.sizes<-function(stattable, sizemin, sizemax) {
	if (nrow(filter(stattable, Size>=sizemin & Size<=sizemax)) == 0) return(no_reads_page(sizemin, sizemax))
	count<-size_counts(stattable, sizemin, sizemax)
	ggplot(count, aes(Size, Count, fill=Type)) +
		geom_bar(stat="identity", position="stack", color="black", linewidth=0.01) +
		facet_wrap(~Sample, ncol=1, scales="free_y") +
		size_fill +
		labs(y="Counts", x="Sizes", fill="", caption=size_caption()) +
		scale_x_continuous(breaks = size_breaks(sizemin, sizemax)) +
		size_theme
}

# The zoom on the sizes of the tracks, the samples side by side on one y axis,
# in reads per million of each sample's trimmed reads, so they compare; past
# ZOOM_PER_ROW samples, in rows of that many.
ZOOM_PER_ROW<-8
plot.sRNA.sizes.zoom<-function(stattable, sizemin, sizemax) {
	if (nrow(filter(stattable, Size>=sizemin & Size<=sizemax)) == 0) return(no_reads_page(sizemin, sizemax))
	count<-size_counts(stattable, sizemin, sizemax, cpm = TRUE)
	ggplot(count, aes(Size, Count, fill=Type)) +
		geom_bar(stat="identity", position="stack", color="black", linewidth=0.01) +
		facet_wrap(~Sample, ncol=min(tot, ZOOM_PER_ROW)) +
		size_fill +
		labs(y="Reads per million trimmed reads", x="Sizes", fill="", caption=size_caption()) +
		scale_x_continuous(breaks = sizemin:sizemax) +
		scale_y_continuous(labels = function(y) format(y, big.mark = ",", scientific = FALSE, trim = TRUE)) +
		size_theme + theme(legend.position = "bottom")
}


pdf(outfile_full, height=tot*2, width=12)
plot.sRNA.sizes(summary_stats, minsize, maxsize)
dev.off()

pdf(outfile_zoom, height=1 + 4*ceiling(tot / ZOOM_PER_ROW), width=max(6, 2.4*min(tot, ZOOM_PER_ROW) + 2))
zoom<-plot.sRNA.sizes.zoom(summary_stats, zoommin, zoommax)
if (inherits(zoom, "ggplot")) print(zoom)
dev.off()
