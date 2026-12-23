#!/usr/bin/env Rscript

library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "name_order.R"))

args = commandArgs(trailingOnly=TRUE)

summary_stats<-args[1]
analysisname<-args[2]
outputfile<-args[3]
env<-args[4]

plot.peak.stats<-function(stattable, name) {
  # The names are text: 01, 1.10, T and NA stay as the sample sheet has them
  table<-read.delim(stattable, header = TRUE, sep="\t", colClasses="character", na.strings=character(0)) %>%
    mutate(Label=paste(Levels,Mark)) %>%
    separate(Selected_peaks, into=c("Selected","temp1"), sep=" ") %>%
    rename(Rep1=Peaks_in_Rep1,Rep2=Peaks_in_Rep2,Merged=Peaks_in_merged,Pseudoreps=Peaks_in_pseudo_reps,IDR=Peaks_in_idr) %>%
    select(-temp1) %>%
    mutate(across(c(Rep1,Rep2,Merged,Pseudoreps,IDR,Selected), as.numeric))
  table$Group<-name_factor(table$Group)
  table$Levels<-name_factor(table$Levels)
  table$Mark<-name_factor(table$Mark)
  table$Label<-as.factor(table$Label)
  table<-gather(table, key="Peak_type",value="Number",Rep1,Rep2,Merged,Pseudoreps,IDR,Selected)
  table$Peak_type<-factor(table$Peak_type, levels=c("Rep1","Rep2","Merged","Pseudoreps","IDR","Selected"))
  table<-arrange(table, desc(Group), desc(Levels), desc(Mark))
  
  plot<-ggplot(table, aes(Label,Number,fill=Peak_type)) +
    geom_bar(stat="identity", position="dodge", color="black", show.legend = T) +
    labs(title=paste("Number of peaks in each",env,"sample of",analysisname), 
         x="",y="Number of peaks", fill="Peaks in:") +
    scale_fill_manual(values = brewer.pal(6,"Paired"), guide = "legend") +
    facet_grid(~Group, scales = "free") +
    theme(axis.text.x=element_text(color="black",size=10, angle=90, vjust=0.5, hjust = 1),
          title = element_text(size=15),
          axis.title.y = element_text(size=12),
          legend.title = element_text(size=12),
          panel.grid=element_blank(),
          panel.grid.major.y = element_line(color="grey"),
          panel.grid.minor.y = element_line(color="grey"),
          axis.ticks=element_blank(),
          panel.background=element_blank(),
          strip.text.x = element_text(size=12),
          strip.background = element_blank())

  plot
}

pdf(outputfile, height=10, width=12)
plot.peak.stats(summary_stats, analysisname)
dev.off()

