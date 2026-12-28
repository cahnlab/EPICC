#!/usr/bin/env Rscript
# Gene expression in RPKM for each RNA-seq sample (rule
# gather_gene_expression_rpkm).
#
# Arguments: counts table, samples table, genes table, output file, all from
# prep_files_for_DEGs (deg_inputs.py):
#   counts  : GID then one column per library named by its Replicate, the
#             featureCounts counts of count_rna (-t exon -g gene_id), with
#             STAR's N_ summary rows
#   samples : Replicate / Sample / Color, one row per library
#   genes   : GID Chr Start Stop Strand Length, featureCounts' annotation
# Output: GID, Sample, RPKM (long), RPKM the mean over the sample's libraries.
#
# Each library is normalised on its own: RPKM = count / (Length in kb) /
# (library size in millions). The library size is the library's summed gene
# counts (reads, or fragments for PE, assigned to a gene), and Length is
# featureCounts' gene length: its exons, overlaps merged, on which the reads
# were counted.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("usage: R_gene_expression_rpkm.R COUNTS SAMPLES GENES OUTPUT")
}
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
source(file.path(script_dir, "deg_common.R"))

# A gene ID is text as it is written: NA, 007 or one with a quote in it
counts <- read.delim(args[1], header = TRUE, check.names = FALSE, quote = "",
                     colClasses = c(GID = "character"), na.strings = character(0))
counts <- counts[!grepl("^N_", counts$GID), ]
targets <- deg_read_targets(args[2])
genes <- read.delim(args[3], header = TRUE, check.names = FALSE, quote = "",
                    colClasses = c(GID = "character", Length = "numeric"), na.strings = character(0))
output <- args[4]

m <- as.matrix(deg_counts(counts, targets))
rownames(m) <- counts$GID
if (anyNA(m)) stop("missing counts in: ", paste(colnames(m)[colSums(is.na(m)) > 0], collapse = ", "))

len <- setNames(genes$Length, genes$GID)
no_len <- setdiff(rownames(m), names(len))
if (length(no_len) > 0) {
  stop(length(no_len), " counted gene(s) missing from the genes table, e.g. ",
       paste(head(no_len, 3), collapse = ", "))
}
len_kb <- as.numeric(len[rownames(m)]) / 1e3
if (any(!(len_kb > 0))) stop("gene(s) with no length: ", paste(head(rownames(m)[!(len_kb > 0)], 3), collapse = ", "))

lib <- colSums(m)
if (any(lib == 0)) stop("no reads assigned to any gene in: ", paste(names(lib)[lib == 0], collapse = ", "))
cat("Library sizes (reads or fragments assigned to genes):\n")
print(lib)

rpkm <- sweep(m / len_kb, 2, lib / 1e6, "/")

out <- do.call(rbind, lapply(unique(targets$Sample), function(s) {
  reps <- targets$Replicate[targets$Sample == s]
  data.frame(GID = rownames(rpkm), Sample = s,
             RPKM = rowMeans(rpkm[, reps, drop = FALSE]),
             check.names = FALSE)
}))

write.table(out, output, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
