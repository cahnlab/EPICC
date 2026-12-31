# Shared by R_call_DMRs_pair_metilene.R and R_calibrate_dmr_min_diff.R: the
# methylation rates of a comparison's replicates, by chromosome.
#
# A large genome has hundreds of millions of cytosines in CHH. All the
# replicates' GRanges at once, with a key per cytosine to join them on, took
# some 440 bytes per cytosine for four replicates. So one replicate is read in
# full at a time and kept as positions and rates only, and the replicates are
# joined one chromosome at a time. genome_memory.py asks for the memory.

# One replicate (an RDS of cache_mc_replicate_for_context): per chromosome its
# positions and their rates, NA where no read covers the cytosine, and the
# number of covered ones.
read_rates <- function(path) {
  gr <- readRDS(path)
  rate <- gr$readsM / gr$readsN
  rate[gr$readsN == 0] <- NA
  chrom <- droplevels(as.factor(seqnames(gr)))
  pos <- start(gr)
  rm(gr)
  rates <- list(pos = split(pos, chrom), rate = split(rate, chrom),
                usable = as.numeric(sum(!is.na(rate))))
  rm(pos, rate, chrom)
  gc(verbose = FALSE)
  rates
}

rates_chroms <- function(reps) sort(unique(unlist(lapply(reps, function(r) names(r$pos)))))

# The replicates on one chromosome: every position that one of them has, and
# each one's rates there. Bismark's reports list every cytosine of the
# context, so all replicates have the same positions; a dmC report lists the
# covered ones only, so they differ.
rates_on <- function(reps, chrom) {
  positions <- lapply(reps, function(r) r$pos[[chrom]])
  every <- sort(unique(unlist(positions)))
  list(pos = every, rates = lapply(seq_along(reps), function(i) {
    if (is.null(positions[[i]])) return(rep(NA_real_, length(every)))
    reps[[i]]$rate[[chrom]][match(every, positions[[i]])]
  }))
}
