# edgeR testing shared by R_call_DEGs.R (genes) and R_call_srna_DEGs.R
# (sRNA clusters). The settings come from deg_options / srna_deg_options
# (workflow/scripts/deg_options.py) as four trailing script arguments:
# test fdr min_log2fc prior_count.
#
#   qlf    glmQLFit + glmQLFTest; a DEG has FDR <= fdr and |logFC| >= min_log2fc
#   treat  glmQLFit + glmTreat(lfc = min_log2fc); a DEG has FDR <= fdr (the
#          test already asks for |logFC| above the cutoff)
#   exact  classic dispersions + exactTest; filtered like qlf
#
# Every pair is sample1 vs sample2: a positive logFC is higher in sample1.

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(RColorBrewer)
})

# One colour per sample, `index` numbering the samples from 1 (Color of the
# samples table): ColorBrewer's qualitative palettes, then, past their last
# colour, the hues of a colour wheel.
deg_sample_colors <- function(index) {
  p <- brewer.pal.info[brewer.pal.info$category == "qual", ]
  colors <- unique(unlist(mapply(brewer.pal, p$maxcolors, rownames(p))))
  more <- max(index) - length(colors)
  if (more > 0) colors <- c(colors, hsv((seq_len(more) - 1) / more, 0.85, 0.7))
  colors[index]
}

# MDS plot of a normalised DGEList, as pages of one PDF: dimensions 1 and 2
# with points, then with replicate labels, then dimensions 2 and 3 the same
# two ways. Dimension 3 needs at least four libraries; with three, only the
# first two pages are drawn. plotMDS needs three (it stops on two: "Only 2
# columns of data"), so two libraries get one page saying so. It needs three
# features too, which a short region file may not have; `what` names one
# ("gene", "region"). Returns the number of pages.
deg_mds_pages <- function(y, file, col, labels, what) {
  pdf(file, 10, 8)
  on.exit(dev.off())
  few <- c(if (ncol(y) < 3) paste(ncol(y), if (ncol(y) == 1) "library" else "libraries"),
           if (nrow(y) < 3) paste0(nrow(y), " ", what, if (nrow(y) != 1) "s"))
  if (length(few) > 0) {
    msg <- paste0("No MDS plot: ", paste(few, collapse = " and "), " (an MDS plot needs at least 3)")
    cat(msg, "\n")
    plot.new()
    text(0.5, 0.5, msg)
    return(invisible(1))
  }
  dims <- list(c(1, 2))
  if (ncol(y) >= 4) dims <- c(dims, list(c(2, 3)))
  else cat("MDS: fewer than four libraries, no page for dimensions 2 and 3\n")
  for (d in dims) {
    title <- paste0("MDS, dimensions ", d[1], " and ", d[2])
    plotMDS(y, col = col, pch = 16, dim.plot = d, main = title)
    plotMDS(y, col = col, labels = labels, dim.plot = d,
            main = paste0(title, ", replicates labelled"))
  }
  invisible(length(dims) * 2)
}

# The counts columns of the libraries in `targets` (Replicate, Sample),
# taken by exact Replicate name in the targets' order: the groups come from
# the targets row by row, so a column is never matched by position or by
# pattern (deg_inputs.py writes both tables).
deg_counts <- function(counts, targets) {
  missing <- setdiff(targets$Replicate, colnames(counts))
  if (length(missing) > 0) {
    stop("no counts column for replicate(s): ", paste(missing, collapse = ", "))
  }
  counts[, targets$Replicate, drop = FALSE]
}

# The features with more than one count per million in at least two libraries.
# Stops, naming them, on libraries without a count, which edgeR can't scale.
deg_filter <- function(counts, what) {
  with_counts <- function(x) {
    empty <- colnames(x)[colSums(x) == 0]
    if (length(empty) > 0) {
      stop("no read on any of the ", what, " in: ", paste(empty, collapse = ", "),
           ". Check these libraries, or take their rows out of the sample file.", call. = FALSE)
    }
    x
  }
  kept <- counts[rowSums(cpm(with_counts(counts)) > 1) >= 2, , drop = FALSE]
  if (nrow(kept) == 0) {
    stop("none of the ", nrow(counts), " ", what, " has more than one count per million in two ",
         "libraries: there is nothing to compare.", call. = FALSE)
  }
  with_counts(kept)
}

# The samples table, with the names read as text, NA included.
deg_read_targets <- function(file) {
  read.delim(file, header = TRUE, check.names = FALSE, na.strings = character(0),
             colClasses = c(Replicate = "character", Sample = "character"))
}

deg_settings_from_args <- function(args, first) {
  if (length(args) < first + 3) {
    stop("expected the DEG settings (test fdr min_log2fc prior_count) from argument ", first)
  }
  s <- list(test = args[first], fdr = as.numeric(args[first + 1]),
            min_log2fc = as.numeric(args[first + 2]),
            prior_count = as.numeric(args[first + 3]))
  if (!s$test %in% c("qlf", "treat", "exact")) stop("unknown DEG test: ", s$test)
  if (anyNA(unlist(s[-1]))) stop("DEG settings must be numbers: ", paste(args[first + 1:3], collapse = " "))
  s
}

deg_describe <- function(s) {
  test <- c(qlf = "glmQLFTest", treat = "glmTreat", exact = "exactTest")[[s$test]]
  paste0(test, ", FDR <= ", s$fdr,
         if (s$test == "treat") ", tested against |log2FC| > " else ", |log2FC| >= ",
         s$min_log2fc)
}

# Whether edgeR can compare the samples: it takes two, and learns how much
# libraries vary from the replicates of at least one of them. Says why when it
# can't; the scripts then call no differential feature (`what`).
deg_comparable <- function(samples, what) {
  why <- if (length(unique(samples)) < 2) "there is only one sample"
         else if (anyDuplicated(samples) == 0) "no sample has a replicate"
  if (is.null(why)) return(TRUE)
  cat("WARNING: ", why, ", and edgeR needs two samples and a replicate of at least one: ",
      "the samples are not compared, and no differential ", what, " are called.\n", sep = "")
  FALSE
}

# Remove the tables and plots of an earlier comparison, which would read as
# this run's when its samples are not compared: `files`, and in each of the
# `folders` those whose name begins with its text of `starts`, no pattern. A
# text that names an analysis ends in the '__' after the genome or target, so
# those of another genome (G_v2) or analysis stay.
deg_clear <- function(files, folders, starts) {
  made <- Map(function(folder, start) {
    found <- list.files(folder)
    file.path(folder, found[startsWith(found, start)])
  }, folders, starts)
  unlink(c(files, unlist(made)), expand = FALSE)
}

# Dispersions (and the QL fit) for every pair at once, for samples that are
# deg_comparable. `y` is a normalised DGEList whose group is `samples`.
deg_prepare <- function(y, samples, s) {
  design <- model.matrix(~ 0 + samples)
  colnames(design) <- levels(samples)
  if (s$test == "exact") {
    y <- estimateCommonDisp(y, verbose = TRUE)
    y <- estimateTagwiseDisp(y)
    fit <- NULL
  } else {
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design, robust = TRUE)
  }
  # Shrunk group log2 means, for volcano x axes only.
  pred <- predFC(y, design, prior.count = s$prior_count,
                 dispersion = y$tagwise.dispersion)
  list(y = y, design = design, fit = fit, pred = pred, settings = s)
}

# All features for one pair, ordered by p-value: logFC logCPM PValue FDR
# (row names are the feature IDs).
deg_pair_table <- function(prep, sample1, sample2) {
  s <- prep$settings
  sample1 <- as.character(sample1)
  sample2 <- as.character(sample2)
  if (s$test == "exact") {
    res <- exactTest(prep$y, pair = c(sample2, sample1))
  } else {
    con <- setNames(numeric(ncol(prep$design)), colnames(prep$design))
    con[[sample1]] <- 1
    con[[sample2]] <- -1
    res <- if (s$test == "treat") {
      glmTreat(prep$fit, contrast = con, lfc = s$min_log2fc)
    } else {
      glmQLFTest(prep$fit, contrast = con)
    }
  }
  out <- as.data.frame(topTags(res, n = Inf, adjust.method = "BH", sort.by = "PValue"))
  out[, c("logFC", "logCPM", "PValue", "FDR")]
}

# UP / DOWN / No for every row of a deg_pair_table.
deg_calls <- function(table, s) {
  sig <- table$FDR <= s$fdr
  if (s$test != "treat") sig <- sig & abs(table$logFC) >= s$min_log2fc
  ifelse(!sig, "No", ifelse(table$logFC > 0, "UP", "DOWN"))
}

deg_shrunk_log2fc <- function(prep, sample1, sample2, ids) {
  d <- prep$pred[, as.character(sample1)] - prep$pred[, as.character(sample2)]
  unname(d[ids])
}

# One volcano plot: shrunk log2FC against -log10(FDR), coloured by the call.
deg_volcano <- function(prep, table, calls, sample1, sample2, feature = "genes") {
  s <- prep$settings
  d <- data.frame(x = deg_shrunk_log2fc(prep, sample1, sample2, rownames(table)),
                  y = -log10(pmax(table$FDR, .Machine$double.xmin)),
                  call = factor(calls, levels = c("No", "DOWN", "UP")))
  d <- d[order(d$call), ]   # significant points on top
  n_up <- sum(calls == "UP")
  n_down <- sum(calls == "DOWN")
  ggplot(d, aes(x, y, colour = call)) +
    geom_point(size = 1.1, alpha = 0.7, stroke = 0) +
    scale_colour_manual(values = c(No = "grey70", DOWN = "#2166ac", UP = "#b2182b"),
                        labels = c(No = "not significant",
                                   DOWN = paste0("down (", n_down, ")"),
                                   UP = paste0("up (", n_up, ")")),
                        drop = FALSE, name = NULL) +
    geom_vline(xintercept = c(-1, 1) * s$min_log2fc, linewidth = 0.3,
               colour = "grey40", linetype = 2) +
    geom_hline(yintercept = -log10(s$fdr), linewidth = 0.3, colour = "grey40", linetype = 2) +
    labs(title = paste0(sample1, " vs ", sample2),
         subtitle = paste0(nrow(table), " ", feature, "; ", deg_describe(s)),
         x = paste0("log2 fold change, shrunk (prior.count = ", s$prior_count, ")"),
         y = "-log10(FDR)") +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
}
