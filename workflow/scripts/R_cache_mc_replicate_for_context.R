#!/usr/bin/env Rscript
# Cache one replicate's CX report, kept to one methylation context, as the
# GRanges DMRcaller::readBismark would give for it: the same object, byte for
# byte, as readBismark(cx_path)[context == ctx], which is what this script did
# before.
#
# readBismark parses every row, and the rule runs once per context, so a
# replicate's report was parsed three times in full. Here pigz and awk keep
# the context's rows before R reads anything, and awk also lists every
# chromosome of the report, since readBismark's seqnames levels are all of
# them (sorted), whether or not a chromosome has a row in this context.
# The GRanges is then built as readBismark builds it. Plant-scale timings in
# dev/docs/design-decisions.md ("CX report cache: one context per job").
suppressPackageStartupMessages(library(GenomicRanges))

args <- commandArgs(trailingOnly = TRUE)
context     <- args[1]
output_path <- args[2]
cx_path     <- args[3]

if (!context %in% c("CG", "CHG", "CHH")) {
  stop(sprintf("unknown methylation context '%s'", context))
}
if (!file.exists(cx_path)) {
  stop(sprintf("CX report not found: %s", cx_path))
}

# In R's session temp dir, which R removes when it exits. awk gets its path
# from the environment: awk -v would process backslash escapes in it.
chrom_file <- tempfile(fileext = ".chroms")
Sys.setenv(EPICC_CX_CHROMS = chrom_file)
# pigz -dcf passes an uncompressed report through as it is, as readBismark
# reads either. pipefail, so a truncated or corrupt report fails the job
# rather than caching the rows before the damage. awk stops on a row that
# hasn't Bismark's 7 fields, in any context: readBismark parsed every row, so
# a damaged one failed each context's job, and still must.
command <- paste(
  "set -o pipefail;",
  "pigz -dcf", shQuote(cx_path), "|",
  "awk -F'\\t'",
  paste0("-v ctx=", shQuote(context)),
  shQuote(paste(
    'NF != 7 { printf "line %d has %d fields, not 7\\n", NR, NF > "/dev/stderr"; exit 3 }',
    '!seen[$1]++ { print $1 > ENVIRON["EPICC_CX_CHROMS"] }',
    "$6 == ctx"
  ))
)
con <- pipe(paste("bash -c", shQuote(command)), open = "r")
cx <- scan(file = con,
           what = list(character(), integer(), character(), integer(),
                       integer(), character(), character()),
           sep = "\t", quiet = TRUE)
status <- close(con)
if (!is.null(status) && status != 0L) {
  # A wait() status: the exit code in the high byte, a signal in the low one.
  why <- if (status %% 256L != 0L) {
    sprintf("killed by signal %d", status %% 256L)
  } else {
    sprintf("exit status %d", status %/% 256L)
  }
  stop(sprintf("reading %s failed (%s)", cx_path, why))
}

# awk writes no chromosome file for a report without rows, which readBismark
# read as an empty GRanges.
chrs <- if (file.exists(chrom_file)) unique(readLines(chrom_file)) else character(0)
chrs <- chrs[order(chrs)]
mdata_ctx <- GRanges(
  seqnames = factor(cx[[1]], levels = chrs),
  ranges = IRanges(start = as.integer(cx[[2]]), end = as.integer(cx[[2]])),
  strand = factor(cx[[3]], levels = c("+", "-")),
  context = factor(cx[[6]], levels = c("CG", "CHG", "CHH")),
  readsM = as.integer(cx[[4]]),
  readsN = as.integer(cx[[4]] + cx[[5]]),
  trinucleotide_context = cx[[7]]
)
cat(sprintf("Cached %d positions for context %s from %s\n",
            length(mdata_ctx), context, basename(cx_path)))
saveRDS(mdata_ctx, output_path)
