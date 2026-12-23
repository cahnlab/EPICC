#!/usr/bin/env Rscript
# Heatmap colour limits per column of one computeMatrix matrix
# (computing_matrix_scales), for R_heatmap.R: "--zMin ... --zMax ...", one value
# per matrix column in column order; empty for heatmaps_scales: default and
# shared, whose limits R_heatmap.R works out.
#
# Usage: R_matrix_scales.R <matrix.gz> <type|sample|default|shared>
#                          <heat_mcg> <heat_mchg> <heat_mchh> <params_heatmap.txt>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("usage: R_matrix_scales.R matrix mode heat_mcg heat_mchg heat_mchh params_heatmap")
}
script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
source(file.path(script_dir, "matrix_io.R"))
source(file.path(script_dir, "plot_scales.R"))

mode <- scale_mode(args[2])
mc <- c(mCG = as.numeric(args[3]), mCHG = as.numeric(args[4]), mCHH = as.numeric(args[5]))

flags <- ""
if (mode %in% c("type", "sample")) {
  flags <- scale_flags(matrix_scales(read_matrix(args[1]), mode, mc_zmax = mc))
}
cat(flags, file = args[6])
