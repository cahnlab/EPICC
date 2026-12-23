# Heatmap colour scales and profile y-limits per matrix column. Sourced after
# matrix_io.R.
#
#   s <- matrix_scales(m, mode = "type", mc_zmax = c(mCG = 100, mCHG = 50, mCHH = 20))
#   s$zmin[i], s$zmax[i]            # colour range of matrix column i
#   y <- profile_ylims(keys, group_means(m, "mean"), "type")
#   y$ymin[i], y$ymax[i]            # y range of matrix column i
#
# One row per matrix column, in column order -- never one per mark. An
# unstranded matrix of a stranded track interleaves each sample's columns
# (s1__X_plus, s1__X_minus, s2__X_plus, ...), so scales must be looked up by
# column (scale_for_column), not handed out in mark blocks.
#
#   heatmaps_scales: type    one range per mark; a column's mark is the last
#                            '__' field of its key, matched exactly (H3K9me
#                            does not take H3K9me2's columns)
#   heatmaps_scales: sample  one range per column
#   heatmaps_scales: default, shared
#                            no per-column limits here: the plots work out
#                            theirs (default_zlim_columns, default_ylim)
# zMin/zMax are the 10th/90th percentiles of a column's values; a column
# holding any missing value counts as having no range -- which is why mC
# columns, which always hold some, take the heat_mcg/heat_mchg/heat_mchh
# fallback. A mark (or column) whose range is 0..0 or missing gets
# 0..heat_m<ctx> for mCG/mCHG/mCHH and 0..0.005 for anything else.
# y limits span the column's (or mark's) average profile over every region
# group, padded by a tenth of the range (or of |max| when the range is 0, or
# 0.01 when both are 0). A profile with no value at all gets 0..0.01.

# The mark (track) of each column key: its last '__' field.
column_marks <- function(keys) {
  vapply(strsplit(keys, "__", fixed = TRUE), function(f) f[length(f)], "")
}

# Percentiles by linear interpolation (R's quantile type 7).
np_percentile <- function(v, q) {
  v <- sort(v)
  n <- length(v)
  vapply(q, function(qq) {
    h <- (n - 1) * (qq / 100)
    lo <- floor(h)
    t <- h - lo
    a <- v[lo + 1]
    b <- v[min(lo + 2, n)]
    d <- b - a
    if (t >= 0.5) b - d * (1 - t) else a + d * t
  }, 0)
}

# The 10th and 90th percentiles of each column's values (NA when the column holds
# a missing value).
column_ranges <- function(m) {
  t(vapply(seq_len(nrow(m$samples)), function(i) {
    v <- m$values[, sample_columns(m, i)]
    if (length(v) == 0 || anyNA(v)) return(c(NA_real_, NA_real_))
    np_percentile(as.vector(v), c(10, 90))
  }, c(0, 0)))
}

# An average profile's range, padded by a tenth.
.pad_range <- function(v) {
  v <- v[!is.na(v)]
  if (length(v) == 0) return(c(0, 0.01))
  lo <- min(v); hi <- max(v)
  pad <- (hi - lo) * 0.1
  if (pad <= 0) pad <- abs(hi) * 0.1
  if (pad <= 0) pad <- 0.01
  c(lo - pad, hi + pad)
}

.z_fallback <- function(mark, mc_zmax) {
  if (mark %in% names(mc_zmax)) c(0, unname(mc_zmax[[mark]])) else c(0, 0.005)
}

# heatmaps_scales as the scripts take it: type | sample | default | shared.
# default and shared write no per-column limits: the plots work out their own.
scale_mode <- function(mode) {
  if (mode %in% c("type", "sample", "default", "shared")) return(mode)
  stop("heatmaps_scales must be type, sample, default or shared, got '", mode,
       "': edit heatmaps_scales in the options file")
}

# The units a mode scales together: column indices per mark (type) or one per
# column (sample). Type mode needs keys of the form {sid}__{track}.
.scale_units <- function(keys, mode) {
  if (mode == "type" && any(!grepl("__", keys, fixed = TRUE))) {
    stop("heatmaps_scales: type needs column keys of the form <sample>__<mark>; got ",
         paste(keys[!grepl("__", keys, fixed = TRUE)], collapse = ", "))
  }
  marks <- column_marks(keys)
  if (mode == "type") split(seq_along(keys), factor(marks, levels = unique(marks)))
  else as.list(seq_along(keys))
}

# y limits per column from average profiles already computed (group_means()
# output: sample, group, x, value), for type | sample: the unit's profile over
# every region group, padded (.pad_range): the limits of exactly the curves a
# plot draws.
profile_ylims <- function(keys, prof, mode = "type") {
  out <- data.frame(key = keys, ymin = NA_real_, ymax = NA_real_, stringsAsFactors = FALSE)
  if (!mode %in% c("type", "sample")) return(out)
  sample <- as.character(prof$sample)
  for (cols in .scale_units(keys, mode)) {
    y <- .pad_range(prof$value[sample %in% keys[cols]])
    out$ymin[cols] <- y[1]; out$ymax[cols] <- y[2]
  }
  out
}

# Colour range per column. `mode`: type | sample; NA throughout for default and
# shared. `mc_zmax`: heat_mcg/heat_mchg/heat_mchh by context name. Returns
# data.frame(key, mark, zmin, zmax).
matrix_scales <- function(m, mode = "type", mc_zmax = c(mCG = 100, mCHG = 50, mCHH = 20)) {
  keys <- m$samples$label
  marks <- column_marks(keys)
  out <- data.frame(key = keys, mark = marks, zmin = NA_real_, zmax = NA_real_,
                    stringsAsFactors = FALSE)
  if (!mode %in% c("type", "sample")) return(out)
  # Every key the pipeline builds is {sid}__{track} (define_key_for_plots);
  # without the '__' there is no mark to scale by (.scale_units stops).
  units <- .scale_units(keys, mode)
  rng <- column_ranges(m)
  for (cols in units) {
    lo <- rng[cols, 1]; hi <- rng[cols, 2]
    z <- c(if (all(is.na(lo))) 0 else min(lo, na.rm = TRUE),
           if (all(is.na(hi))) 0 else max(hi, na.rm = TRUE))
    if (z[1] == 0 && z[2] == 0) z <- .z_fallback(marks[cols[1]], mc_zmax)
    out$zmin[cols] <- z[1]; out$zmax[cols] <- z[2]
  }
  out
}

# A colour range over the values of `ncols` columns (`get(j)` returns column j,
# as read_matrix_table's table holds it): their 1st to 98th percentiles
# (quantile()'s type 7), or their full range when a value is missing or the
# percentiles are equal. In memory proportional to one column: the values are
# counted into 2^16 buckets of their range, and only the buckets holding the
# wanted ranks are sorted.
default_zlim_columns <- function(get, ncols) {
  n <- 0; lo <- Inf; hi <- -Inf
  for (j in seq_len(ncols)) {
    v <- get(j)
    if (anyNA(v)) return(.range_columns(get, ncols))   # a missing value: the full range
    n <- n + length(v)
    if (length(v)) { lo <- min(lo, v); hi <- max(hi, v) }
  }
  if (n == 0) return(c(0, 1))
  index <- 1 + (n - 1) * c(0.01, 0.98)
  ranks <- sort(unique(c(floor(index), ceiling(index))))
  value_at <- if (hi == lo) setNames(rep(lo, length(ranks)), ranks) else {
    nb <- 65536
    breaks <- seq(lo, hi, length.out = nb + 1)
    counts <- numeric(nb)
    for (j in seq_len(ncols)) {
      counts <- counts + tabulate(findInterval(get(j), breaks, rightmost.closed = TRUE,
                                               all.inside = TRUE), nb)
    }
    cum <- cumsum(counts)
    bucket <- findInterval(ranks - 1, cum) + 1           # bucket holding each rank
    want <- unique(bucket)
    held <- unlist(lapply(seq_len(ncols), function(j) {
      v <- get(j)
      v[findInterval(v, breaks, rightmost.closed = TRUE, all.inside = TRUE) %in% want]
    }), use.names = FALSE)
    held <- sort(held)
    before <- c(0, cum)[want]                            # values below each wanted bucket
    first <- cumsum(c(0, counts[want]))[seq_along(want)] # where each bucket starts in `held`
    setNames(vapply(seq_along(ranks), function(k) {
      w <- match(bucket[k], want)
      held[first[w] + ranks[k] - before[w]]
    }, 0), ranks)
  }
  q <- vapply(index, function(i) {
    a <- value_at[[as.character(floor(i))]]
    b <- value_at[[as.character(ceiling(i))]]
    h <- i - floor(i)
    if (i > floor(i) && b != a) (1 - h) * a + h * b else a
  }, 0)
  if (q[2] <= q[1]) q <- c(lo, hi)
  q
}

.range_columns <- function(get, ncols) {
  lo <- Inf; hi <- -Inf
  for (j in seq_len(ncols)) {
    v <- get(j)
    v <- v[!is.na(v)]
    if (length(v)) { lo <- min(lo, v); hi <- max(hi, v) }
  }
  if (!is.finite(lo)) c(0, 1) else c(lo, hi)
}

# A y range over average profiles: their range with 5% margins.
default_ylim <- function(prof) {
  p <- prof$value[!is.na(prof$value)]
  y <- if (length(p) == 0) c(0, 1) else range(p)
  d <- if (y[2] > y[1]) (y[2] - y[1]) * 0.05 else max(abs(y[2]) * 0.05, 0.01)
  c(y[1] - d, y[2] + d)
}

# The colour limits of one column, by key or index, never by position within a
# mark.
scale_for_column <- function(scales, column) {
  i <- if (is.character(column)) match(column, scales$key) else column
  if (is.na(i) || i < 1 || i > nrow(scales)) stop("No scale for column ", column)
  scales[i, c("zmin", "zmax")]
}

# One y range for a plot that draws every column on one axis
# (Profile_pergroup__): the lowest ymin and highest ymax.
shared_ylim <- function(scales) {
  if (all(is.na(scales$ymin))) return(c(NA_real_, NA_real_))
  c(min(scales$ymin, na.rm = TRUE), max(scales$ymax, na.rm = TRUE))
}

# The line computing_matrix_scales writes for R_heatmap.R (read_heatmap_zlim):
# "--zMin ... --zMax ...", one value per column at full precision; empty for
# default and shared.
scale_flags <- function(scales) {
  if (all(is.na(scales$zmin))) return("")
  z <- function(x) paste(vapply(x, .shortest, ""), collapse = " ")
  paste0("--zMin ", z(scales$zmin), " --zMax ", z(scales$zmax))
}

# A number with as few digits as identify its double (at most 17), in plain
# notation for the magnitudes scales take.
.shortest <- function(x) {
  if (x == 0) return("0")
  for (d in 1:17) {
    s <- trimws(formatC(x, format = "g", digits = d))
    if (as.numeric(s) == x) break
  }
  e <- floor(log10(abs(x)))
  if (e >= -4 && e < 16) {
    s <- formatC(x, format = "f", digits = max(d - 1 - e, 0))
    if (grepl(".", s, fixed = TRUE)) s <- sub("0+$", "", s)
    s <- sub("\\.$", "", s)
  }
  trimws(s)
}
