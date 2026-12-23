#!/usr/bin/env Rscript

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(RColorBrewer)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "name_order.R"))

args = commandArgs(trailingOnly=TRUE)

summary_stats<-args[1]
analysisname<-args[2]
outputfile<-args[3]

plot.mapping.stats<-function(stattable, name) {
  # The names are text: 01, 1.10, T and NA stay as the sample sheet has them
  table<-read.delim(stattable, header = TRUE, sep="\t", colClasses="character", na.strings=character(0)) %>%
    mutate(Total_reads=as.numeric(Total_reads))
  # Input (prepping_mapping_stats): a BAM used as it is is marked with "*"
  prealigned<-any(table$Input == "pre-aligned BAM", na.rm = TRUE)
  table<-table %>%
    mutate(Label=paste0(paste(Levels,Sample,Rep), ifelse(Input == "pre-aligned BAM", " *", ""))) %>%
    separate(Passing_filtering, into=c("filt","temp1"), sep=" ") %>%
    separate(All_mapped_reads, into=c("all","temp2"), sep=" ") %>%
    separate(Uniquely_mapped_reads, into=c("unique","temp3"), sep=" ") %>%
    select(-Reference_genome, -temp1, -temp2, -temp3)
  
  table$Group<-name_factor(table$Group)
  table$Levels<-name_factor(table$Levels)
  table$Sample<-name_factor(table$Sample)
  table$Rep<-name_factor(table$Rep)
  table$filt<-as.numeric(table$filt)
  table$all<-as.numeric(table$all)
  table$unique<-as.numeric(table$unique)

  # Drop samples with no alignment stats (e.g. dmC from pre-computed bedMethyl)
  table<-table %>% filter(!is.na(Total_reads))
  if (nrow(table) == 0) {
    plot.new()
    text(0.5, 0.5, "No mapping statistics available", cex=1.5, col="grey50")
    return(invisible(NULL))
  }

  # unmapped among the reads that passed filtering: the filtered ones are
  # their own part
  table<-table %>% mutate(Filtered=Total_reads-filt, unmapped=filt-all, multi=all-unique) %>%
    select(-filt, -all) %>%
    gather(key="Read_type",value="Count", Filtered, unmapped, multi, unique) %>%
    group_by(Group,Levels,Sample,Rep,Read_type)
  
  table$Count<-as.numeric(table$Count)
  table$Read_type<-factor(table$Read_type, 
                          levels = rev(c("unique","multi","unmapped","Filtered")),
                          labels = rev(c("Uniquely mapped","Multi-mapping","Unmapped","Filtered")))
  table<-arrange(table, desc(Group), desc(Levels), desc(Sample), desc(Rep))
  order<-unique(table$Label)
  table$Label<-factor(table$Label, levels=rev(order))
  
  plot1<-ggplot(table, aes(Label, Count, fill=Read_type)) +
    geom_bar(stat="identity", position="fill", colour="black", show.legend = T) +
    labs(title="", x="",y="", fill="Reads") +
    scale_fill_manual(values = brewer.pal(4,"Paired")) +
    scale_y_continuous("Percentage", labels=c(0,25,50,75,100)) +
    facet_grid(~Group, scales = "free_x") +
    theme(axis.text.x=element_blank(), 
          panel.grid=element_blank(),
          panel.grid.major.y = element_line(colour="grey"),
          axis.ticks=element_blank(),
          panel.background=element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size=12))
  
  # the axis ends just above the largest library (pretty breaks)
  ybreaks<-pretty(c(0, max(table$Total_reads)))
  ymax<-max(ybreaks)
  ylims<-c(0, ymax)
  ylabels<-c(round(ybreaks/1e6, 2))
  smax<-max(table$Total_reads)
  smin<-min(table$Total_reads)
  sbreaks<-c(smin,smax)
  slabels<-c(paste(round(smin/1e6, 1), "M in min"),paste(round(smax/1e6, 1), "M in max"))
  
  plot2<-ggplot(table, aes(Label, Count, fill=Read_type)) +
    geom_bar(stat="identity", position="stack", colour="black", show.legend = F) +
    guides(colour="none", fill="none") +
    labs(title = "", x="",y="", fill="") +
    scale_fill_manual(values = brewer.pal(4,"Paired")) +
    scale_y_continuous("Million reads", breaks=ybreaks, limits=ylims, labels=ylabels,
                       sec.axis = dup_axis(name = "", breaks=sbreaks, labels=slabels)) +
    geom_hline(yintercept=smin, color="red", linetype="dashed") + 
    geom_hline(yintercept=smax, color="red", linetype="dashed") +
    facet_grid(~Group, scales = "free_x") +
    theme(axis.text.x=element_text(color="black", size=10, angle=90, vjust=0.5, hjust = 1),
          axis.ticks.x=element_blank(), 
          panel.grid.major.x=element_blank(),
          axis.ticks.y.left=element_line(colour="grey"),
          panel.grid.major.y = element_line(colour="grey"), 
          axis.text.y.right=element_text(colour="red"),
          axis.ticks.y.right=element_line(colour="red"),
          panel.background = element_blank(),
          strip.background = element_blank(),
          strip.text = element_blank())
  
  title<-ggdraw() +
    draw_label(paste("Mapping statistics for",name,"samples"), 
               size = 12, fontface="bold", y = if (prealigned) 0.65 else 0.5)
  if (prealigned) {
    title<-title + draw_label(paste("* pre-aligned sample: its BAM is used as it is;",
                                    "every read it holds counts as passing filtering"),
                              size = 9, y = 0.2)
  }
  
  plot_grid(title, plot1, plot2, ncol=1, align="v", axis="lr", rel_heights = c(0.2,1,2.5))
}  

pdf(outputfile, height=10, width=12)
plot.mapping.stats(summary_stats, analysisname)
dev.off()

