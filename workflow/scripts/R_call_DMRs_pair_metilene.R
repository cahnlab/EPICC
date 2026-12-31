#!/usr/bin/env Rscript
# Metilene-backed driver for the call_DMRs_for_pair_context rule.
#
# Reads the per-(replicate, context) RDS caches produced by
# cache_mc_replicate_for_context, writes a metilene-format TSV (chr,
# pos, per-replicate methylation rate columns), calls the metilene
# binary, parses its BED-like output, and writes our standard DMR
# table + per-context hyper/hypo counts file.
#
# Per-context thresholds are passed as command-line args from the Snakemake
# rule and are configurable via dmr_thresholds: in epicc-options.yaml.
# Plant-tuned defaults: -d CG=0.3, CHG=0.2, CHH=0.1; -v CG/CHG=0.7, CHH=0.3
# (valley lowered for CHH because per-site CHH signal is intrinsically noisy).

suppressPackageStartupMessages({
  library(GenomicRanges)
})
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "methylation_rates.R"))

args <- commandArgs(trailingOnly = TRUE)
threads         <- as.integer(args[1])
context         <- args[2]
chromsizes_path <- args[3]  # unused (kept for arg-order parity with DMRcaller path)
dmrs_out        <- args[4]
counts_out      <- args[5]
# Threshold args[6:15] — shared (min_diff, min_cytosines, q_value) + caller-specific
min_diff        <- as.numeric(args[6])   # -d: mean methylation difference threshold
min_cytosines   <- as.integer(args[7])   # -m: minimum CpGs per DMR
# args[8] (bin_size), args[10] (min_gap), args[12] (min_reads) are
# dmrcaller-specific with no metilene equivalent — ignored here. (metilene
# has no between-DMR merge step and consumes per-position rates, not coverage.)
q_value         <- as.numeric(args[9])   # significance cutoff applied to metilene's
                                         # q-value (col 4), Bonferroni-corrected (its
                                         # default, -c 1); see filtering below
min_size        <- as.integer(args[11])  # minimum DMR length (nt); post-hoc filter,
                                         # equivalent to DMRcaller minSize and to
                                         # metilene_output.pl's -l (end-start >= length)
maxdist         <- as.integer(args[13])  # -M/--maxdist: maximum distance (nt) between
                                         # adjacent CpGs joinable into one segment
valley          <- as.numeric(args[14])  # -v: per-position valley filter
maxseg          <- as.integer(args[15])  # -G: max segment length (-1 = no cap)
n1              <- as.integer(args[16])
reps1_paths     <- args[17:(16 + n1)]
reps2_paths     <- args[(17 + n1):length(args)]
n2 <- length(reps2_paths)

# ---------------------------------------------------------------------------
# Per-context metilene parameters (read from command-line args, configured
# via dmr_thresholds: in epicc-options.yaml)
# ---------------------------------------------------------------------------
# maxseg (-G) caps the maximum continuous segment length. Default -1 (no cap)
# works for CG and CHG. CHH on dense-coverage long chromosomes (e.g. ColCEN
# Chr1) produces single segments of ~8 million cytosines that drive metilene
# RSS to 400-700 GB and OOM-kill the job, and metilene's time grows with the
# square of the cap, most of all between samples with few DMRs, so the default
# config caps CHH at 1000 (dev/docs/design-decisions.md, DNA Methylation).
p <- list(d = min_diff, m = min_cytosines, M = maxdist, v = valley, G = maxseg)

cat(sprintf("R_call_DMRs_pair_metilene.R: n1=%d n2=%d context=%s threads=%d\n",
            n1, n2, context, threads))

# Prominent warning when either group has fewer than 2 replicates.
# Metilene's MWU and 2D-KS tests assume biological replication; with
# n=1 in either group there is no variance estimate and the reported
# q-values are NOT meaningful significance values (effectively a sign
# test on the single observation).
if (n1 < 2 || n2 < 2) {
  bar <- strrep("=", 78)
  msg <- paste(
    "", bar,
    sprintf("WARNING: metilene called with insufficient replicates (n1=%d, n2=%d)", n1, n2),
    bar,
    "  Metilene's MWU and 2D-KS tests assume biological replication.",
    "  With n=1 in either group there is no variance estimate, so the",
    "  reported q-values are NOT meaningful significance values --",
    "  treat the output as candidate DMR coordinates only, not as",
    "  statistically supported calls.",
    "",
    "  For meaningful q-values, rerun with >=2 biological replicates",
    "  in each group.",
    bar, "",
    sep = "\n"
  )
  cat(msg, file = stderr())
}

# ---------------------------------------------------------------------------
# Load per-replicate RDS caches: the methylation rate at each position
# ---------------------------------------------------------------------------
all_reps <- lapply(c(reps1_paths, reps2_paths), read_rates)

# Metilene segfaults (SIGSEGV, exit 139) when a group has no usable value at
# any position -- it still allocates and walks the per-group value arrays it
# never filled. That happens whenever a replicate's CX report is all-zero
# coverage, e.g. a sample whose FASTQ came back empty. Refuse the run here so
# the failure names the sample instead of surfacing as a core dump.
all_names <- c(paste0("g1_v", seq_len(n1)), paste0("g2_v", seq_len(n2)))
all_paths <- c(reps1_paths, reps2_paths)
usable <- vapply(all_reps, function(r) r$usable, numeric(1))
if (any(usable == 0)) {
  dead <- which(usable == 0)
  stop(sprintf(
    paste0("no covered %s position in %d of %d replicate(s): %s\n",
           "  Cached from: %s\n",
           "  These samples have zero coverage in this context, so metilene has ",
           "nothing to test. Check the mapping reports for them.\n",
           "  A dmC (ONT/PacBio) sample from a CpG-only basecalling model has ",
           "no %s calls at all: list only the contexts its calls cover in ",
           "methylation_contexts (e.g. [\"CG\"]), or call the reads with an ",
           "all-context model (Dorado's 5mC_5hmC models)."),
    context, length(dead), length(all_reps),
    paste(all_names[dead], collapse = ", "),
    paste(all_paths[dead], collapse = ", "), context))
}

# ---------------------------------------------------------------------------
# Write the metilene input TSV
# ---------------------------------------------------------------------------
sample_names <- all_names

tmpdir <- Sys.getenv("TMPDIR", "/tmp")
pid <- Sys.getpid()
input_tsv  <- file.path(tmpdir, sprintf("metilene_input_%s_%d.tsv",  context, pid))
output_tsv <- file.path(tmpdir, sprintf("metilene_output_%s_%d.tsv", context, pid))

# Header line (metilene -h: tab-separated; "chr\tpos\t<sample1>\t<sample2>\t..."),
# then one chromosome at a time. metilene reads "." as missing.
con <- file(input_tsv, "w")
writeLines(paste(c("chr", "pos", sample_names), collapse = "\t"), con)
n_pos <- 0
for (chrom in rates_chroms(all_reps)) {
  sites <- rates_on(all_reps, chrom)
  columns <- lapply(sites$rates, function(rate) {
    text <- sprintf("%.4f", rate)
    text[is.na(rate)] <- "."
    text
  })
  # %d: paste would write position 100000 as 1e+05
  writeLines(do.call(paste, c(list(chrom, sprintf("%d", sites$pos)), columns, sep = "\t")), con)
  n_pos <- n_pos + length(sites$pos)
}
close(con)
rm(all_reps)
invisible(gc(verbose = FALSE))
cat(sprintf("Wrote metilene input: %s (%.0f positions, %d samples)\n",
            input_tsv, n_pos, length(sample_names)))

# ---------------------------------------------------------------------------
# Run metilene
# ---------------------------------------------------------------------------
metilene_args <- c(
  "-a", "g1",
  "-b", "g2",
  "-d", as.character(p$d),
  "-m", as.character(p$m),
  "-M", as.character(p$M),
  # -G only when capping segment length. Passing `-G -1` as a "no cap"
  # sentinel breaks metilene's argparser (it reads `-1` as another flag);
  # metilene's internal default for --maxseg is already -1 (no cap), so
  # omitting -G is the correct way to express "no cap".
  if (p$G > 0L) c("-G", as.character(p$G)) else character(0),
  "-v", as.character(p$v),
  "-t", as.character(max(1L, threads)),
  "-X", "1",
  "-Y", "1",
  input_tsv
)
cat("Running: metilene", paste(metilene_args, collapse = " "), "\n")
rc <- system2("metilene", args = metilene_args, stdout = output_tsv)
cat(sprintf("metilene exit code: %d\n", rc))
if (rc != 0) stop(sprintf("metilene failed (exit %d)", rc))

# ---------------------------------------------------------------------------
# Parse metilene output and translate to our standard DMR table
# ---------------------------------------------------------------------------
# metilene de-novo (-f 1) output columns:
#   chr  start  end  q-value  meth-diff  #cpgs  pMWU  p2D-KS  mean-g1  mean-g2
# No header. start is 0-based, end is BED-style exclusive.
out_cols <- c("Chr", "Start", "End", "qValue", "meth_diff",
              "n_cpgs", "pMWU", "p2D_KS", "mean_g1", "mean_g2")
# metilene writes nothing when it finds no segment. Chromosome names are taken
# as they are: pangenomes have a '#' in them (B73#0#chr1).
res <- if (file.size(output_tsv) == 0) {
  cat("Note: metilene found no segment\n")
  data.frame()
} else {
  read.table(output_tsv, sep = "\t", header = FALSE,
             col.names = out_cols, colClasses = c(Chr = "character"),
             comment.char = "", quote = "", na.strings = character(0),
             stringsAsFactors = FALSE)
}

# Post-hoc filters. metilene emits every candidate segment that clears the
# segmentation-stage effect-size/CpG filters (-d/-m), but does NOT apply a
# significance or DMR-length cutoff — that is the job of the second-stage
# metilene_output tool (`-q`/`-l`), which we replicate here. DMRcaller applies
# both internally (pValueThreshold on its BH-adjusted pValue, and minSize) and
# returns only passing regions, so with the filter here both _DMRs.txt tables
# are filtered at `q_value` and `min_size`. The corrections differ: metilene's
# qValue is Bonferroni's, stricter than DMRcaller's BH one.
# The strict `<` on qValue and `>=` on length match metilene_output.pl exactly.
n_called <- nrow(res)
if (n_called > 0) {
  res <- res[!is.na(res$qValue) &
               res$qValue < q_value &
               (res$End - res$Start) >= min_size, , drop = FALSE]
  cat(sprintf("metilene: %d candidate segments, %d pass qValue < %g & length >= %d\n",
              n_called, nrow(res), q_value, min_size))
}

if (nrow(res) > 0) {
  df_out <- data.frame(
    Chr          = res$Chr,
    Start        = res$Start,
    End          = res$End,
    firstsample  = res$mean_g1,
    secondsample = res$mean_g2,
    qValue       = res$qValue,
    Delta        = res$mean_g1 - res$mean_g2
  )
  write.table(df_out, dmrs_out, sep = "\t",
              row.names = FALSE, col.names = TRUE, quote = FALSE)
  n_hyper <- sum(df_out$Delta > 0)
  n_hypo  <- sum(df_out$Delta <= 0)
  cat(sprintf("Wrote %d DMRs (hyper=%d, hypo=%d) to %s\n",
              nrow(df_out), n_hyper, n_hypo, dmrs_out))
} else {
  write.table(data.frame(Chr = character(), Start = integer(), End = integer(),
                         firstsample = numeric(), secondsample = numeric(),
                         qValue = numeric(), Delta = numeric()),
              dmrs_out, sep = "\t",
              row.names = FALSE, col.names = TRUE, quote = FALSE)
  n_hyper <- 0L; n_hypo <- 0L
  cat(sprintf("No DMRs called; wrote empty header to %s\n", dmrs_out))
}

counts <- data.frame(Type = c("hyper", "hypo"))
counts[[paste0(context, "_DMRs")]] <- c(n_hyper, n_hypo)
write.table(counts, counts_out, sep = "\t",
            row.names = FALSE, col.names = TRUE, quote = FALSE)

# Cleanup TMPDIR scratch
suppressWarnings(file.remove(input_tsv, output_tsv))
