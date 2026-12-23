# Shared by the DMRcaller scripts (R_call_DMRs_pair.R, R_call_DMRs_custom.R).

# The replicates of a comparison with the same cytosines in each, which
# joinReplicates and the pooling need: they drop those that one replicate
# lacks. Bismark's reports list every cytosine of the genome, those of dmC
# samples only the covered ones: the missing ones are added, with 0 reads. A
# cytosine is keyed on one number, its chromosome's rank and its position (as
# in R_call_DMRs_pair_metilene.R): a whole genome's worth of strings is too much.
on_same_positions <- function(reps) {
    chr_levels <- sort(unique(unlist(lapply(reps, seqlevels))))
    key <- function(gr) match(as.character(seqnames(gr)), chr_levels) * 1e10 + start(gr)
    keys <- lapply(reps, key)
    same <- function(k) length(k) == length(keys[[1]]) && !anyNA(match(k, keys[[1]]))
    if (all(vapply(keys, same, logical(1)))) return(reps)
    every <- do.call(c, lapply(reps, function(gr) { seqlevels(gr) <- chr_levels; gr }))
    every_keys <- unlist(keys)
    first <- which(!duplicated(every_keys))
    first <- first[order(every_keys[first])]
    every <- every[first]
    lapply(seq_along(reps), function(i) {
        at <- match(every_keys[first], keys[[i]])
        full <- every
        full$readsM <- ifelse(is.na(at), 0L, reps[[i]]$readsM[at])
        full$readsN <- ifelse(is.na(at), 0L, reps[[i]]$readsN[at])
        full
    })
}

# Every sample's replicates summed into one: `samples` is a list of replicate
# lists.
pool_samples <- function(samples) {
    reps <- on_same_positions(unlist(samples, recursive = FALSE))
    of <- rep(seq_along(samples), lengths(samples))
    lapply(split(reps, of), function(x) Reduce(poolTwoMethylationDatasets, x))
}
