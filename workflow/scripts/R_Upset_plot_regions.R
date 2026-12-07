#!/usr/bin/env Rscript

# UpSet plot of peaks (ChIP, ATAC, all_chip) or RAMPAGE TSS. Arguments:
#   1 merged regions  2 annotated regions  3 env  4 types (marks)
#   5 label=type map  6 id=label map  7 output pdf  8 n_intersections (30)
#   9, 10 unused (sRNA only)  11 label=sample map (replicates of one sample
#     share a band; default: every set its own)

library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexUpset)
library(RColorBrewer)
library(patchwork)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "upset_common.R"))

args = commandArgs(trailingOnly=TRUE)

merged<-read.delim(args[1], header = TRUE)
# the merged file names its region column PeakID or TSSID
colnames(merged)[4]<-"RegionID"
# one row per region (bedtools closest repeats ties)
annotated<-read.delim(args[2], header = TRUE) %>%
	distinct(RegionID, .keep_all = TRUE) %>%
	transmute(RegionID, Category, Distance = abs(Distance) + 1)
env<-args[3]
types<-unlist(strsplit(args[4], ":"))
label_types<-parse_label_types(args[5])
id_labels<-parse_label_types(args[6])
output<-args[7]
n_intersections<-upset_n_intersections(args)
unit<-if (env == "RAMPAGE") "TSS" else "peaks"
title<-paste(env, unit)
merged$Samples<-recode_sample_ids(merged$Samples, id_labels, NULL)
set_sample<-upset_sample_map(args, unname(id_labels))

sampleslist<-unique(unlist(strsplit(as.character(merged$Samples), ",")))

# upset() needs two sets: placeholder pdf otherwise
if (length(sampleslist) < 2) {
	pdf(output, height = 10, width = 10)
	upset_placeholder(title, if (length(sampleslist) < 1) {
		paste0("No sample has any ", unit, " - UpSet plot skipped")
	} else {
		paste0("Only one sample has ", unit, " (", sampleslist, ") - UpSet plot needs at least two")
	})
	dev.off()
	quit(save = "no", status = 0)
}

mat<-separate_rows(merged, Samples, sep = ",") %>%
	mutate(value=1) %>%
	distinct(RegionID, Samples, .keep_all = TRUE) %>%
	pivot_wider(names_from = Samples, values_from = value, values_fill = 0) %>%
	merge(annotated, by="RegionID")
mat$Category<-factor(mat$Category, levels=names(upset_category_colors))

type_cols<-upset_type_cols(types, label_types, sampleslist)
sets<-upset_order_sets(sampleslist, label_types, types)

# Okabe-Ito (no yellow, no black), then the qualitative Brewer palettes
qual<-brewer.pal.info[brewer.pal.info$category == 'qual',]
colorlist<-c("#0072B2", "#009E73", "#E69F00", "#D55E00", "#CC79A7", "#56B4E9",
             unlist(mapply(brewer.pal, qual$maxcolors, rownames(qual))))
colmarks<-c(setNames(colorlist[seq_along(types)], types), "Mix"="grey75")

shown<-upset_shown(mat, sets, n_intersections)
queries<-upset_type_queries(shown$shown, sets, type_cols, colmarks)

# violin colour: the mark when every sample of the region has that mark
mat$exclusive_mark<-"Mix"
for (type in types) {
	exclu<-rowSums(mat[, type_cols[[type]], drop=FALSE]) == rowSums(mat[, sampleslist, drop=FALSE])
	mat$exclusive_mark[exclu]<-type
}
n_regions<-nrow(mat)
n_total<-upset_count_intersections(mat, sets)
mat<-mat[shown$keep, , drop=FALSE]
keys<-names(colmarks)[names(colmarks) %in% unique(mat$exclusive_mark)]
n_used<-length(upset_used_sets(sets, shown$shown))

plot<-upset(mat, sets, name=if (unit == "TSS") "TSS" else "Peaks",
      mode='exclusive_intersection',
      n_intersections=n_intersections,
      sort_sets=FALSE,
      height_ratio = upset_matrix_ratio(n_used),
      base_annotations = upset_shared_bars(paste("Shared", unit)),
      annotations = list(
        'Distance to closest gene' = (
          ggplot(mapping = aes(x=intersection, y=Distance, fill = exclusive_mark)) +
            geom_violin(scale="width", na.rm=TRUE, color = "black") +
            scale_y_continuous(trans = "log10",
                               labels=scales::label_number(accuracy = 1, scale_cut = scales::cut_si("bp"))) +
            scale_fill_manual(values=colmarks[keys], limits=keys, name="Exclusive marks"))
      ),
      queries = queries,
      set_sizes = upset_set_size_panel(mat, sets, shown$totals, n_intersections, paste("Total", unit)),
      matrix = upset_matrix(),
      themes = upset_themes(),
      stripes = upset_sample_bands(upset_drawn_sets(mat, sets, n_intersections),
                                   set_sample, label_types)
)

page_h<-upset_page_height(n_used)
pdf(output, height = page_h, width = upset_page_width(n_intersections))
print(upset_fit_page(plot, n_used, page_h) +
      plot_annotation(title = title, subtitle = upset_subtitle(n_regions, n_total, n_intersections, unit)))
invisible(dev.off())
