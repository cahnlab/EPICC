#!/usr/bin/env Rscript
# Heatmap__ for one computeMatrix matrix (plotting_heatmap_on_targetfile),
# drawn in R with ComplexHeatmap from the matrix itself (plot_heatmap.R).
#
# Usage: R_heatmap.R <matrix.gz> <columns.tsv> <regions|tss|tes> <env>
#                    <type|sample|default|shared> <mean|median> <no|mean|median>
#                    <params_heatmap.txt> <Heatmap__.pdf> <sorted_regions.bed>
#                    [theme.json]
#
# columns.tsv: the display table (read_display_table), a row per matrix column in
# plot order (matrix_sample_labels.py; plot_order), which the heatmaps follow.
# params_heatmap.txt: the "--zMin ... --zMax ..." computing_matrix_scales
# writes, one value per column in the matrix's own column order; empty under
# heatmaps_scales: default and shared, when the scales are worked out here
# (default_heatmap_zlim: one per data type, or one over every column for
# shared). The top profiles'
# y-limits come from the very curves drawn, as in Profile__.
#
# Rows sort within each region group (heatmaps_sort_options: mean/median =
# descend by that summary, no = keep), on every column, except in the all env:
# there on the non-mC columns, so mC is read against the other marks' order (a
# run with nothing but mC sorts on mC).

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 10:11) {
  stop("usage: R_heatmap.R matrix columns.tsv kind env mode average sort ",
       "params_heatmap heatmap.pdf sorted_regions.bed [theme.json]")
}
script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
for (f in c("matrix_io.R", "plot_scales.R", "plot_theme.R", "plot_profile.R", "plot_heatmap.R")) {
  source(file.path(script_dir, f))
}

kind <- args[3]
env <- args[4]
mode <- scale_mode(args[5])
average <- args[6]
if (!average %in% c("mean", "median")) stop("profiles_scale must be mean or median, got ", average)
sort_opt <- args[7]
sort <- switch(sort_opt, no = c("keep", "mean"), mean = c("descend", "mean"),
               median = c("descend", "median"),
               stop("heatmaps_sort_options must be no, mean or median, got '", sort_opt,
                    "': edit heatmaps_sort_options in the options file"))
th <- epicc_theme(if (length(args) == 11) args[11] else NULL)

m <- read_matrix_table(args[1])
display <- read_display_table(args[2])

# params_heatmap lists one value per column in the matrix's own column
# order: read it before the columns move to the plot order.
keys <- m$samples$label
zlim <- read_heatmap_zlim(args[8], keys)
m <- order_samples(m, display$key)
if (is.null(zlim)) zlim <- default_heatmap_zlim(m, display, shared = mode == "shared")
# epicc output --heatmap-plot-range: a column's colour scale on its range.
zlim <- apply_zranges(zlim, display)

prep <- prepare_heatmap(m, display, th, sort[1], sort[2], average, env)
# The table is no longer needed: everything the figure draws is in `prep`.
m$table <- NULL
invisible(gc())

# Top profiles on Profile__'s limits (drawn unless the theme's heatmap_profile
# is false) (each column its own range under default,
# one range over every column under shared).
# epicc output --profile-plot-range sets them as it sets the metaplots'.
ylim <- apply_ranges(profile_limits(m, prep$d, mode, per_column = mode == "default"), display)
write_sorted_regions(m, prep$ord, args[10])
fig <- build_heatmap(m, display, th, prep, zlim, ylim, kind)
draw_heatmap_pdf(fig, args[9])
