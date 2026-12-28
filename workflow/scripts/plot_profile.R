# Average-profile drawing shared by the R metaplots.
#
# Sourced after matrix_io.R, plot_scales.R and plot_theme.R (R_profile.R does
# all four). The heatmaps draw their top profiles from the same profile_data()
# and profile_limits(), so their curves and axes are the ones Profile__ shows:
#
#   d   <- profile_data(m, "mean", spread = "none")   # one row per sample x group x bin
#   lim <- profile_limits(m, d, "type")              # per-column y range of those curves
#   p   <- profile_ggplot(d, ...)                     # the ggplot itself
#
# and the three EPICC profile plots on top of them:
#
#   plot_profile_per_column(m, display, ...)  Profile__: a panel per matrix
#                                             column, a line per region group
#   plot_profile_per_group(m, display, ...)   Profile_pergroup__: a panel per
#                                             region group, a line per column
#                                             (colour = sample, dash = mark)
#   plot_profile_per_mark(m, display, ...)    Profile_permark__: a panel per
#                                             mark, a line per sample, region
#                                             groups told apart by dash
#   plot_profile_by_context(m, display, ...)  Profile_pergroup__ for mC and
#                                             all: a panel per region group x
#                                             mark (the context for mC)
#
# The curves and the y-limits come from the same group_means() call with the
# same `average`, so no curve leaves its own axis. (deeptools drew Profile__
# with its default mean even under profiles_scale: median, while the limits
# came from the median.)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

if (!exists("%||%", baseenv())) `%||%` <- function(a, b) if (is.null(a)) b else a

# Average profile per matrix column and region group, in long form: sample
# (column key), group, x (0-based bin), value, and lo/hi for a shaded band
# when `spread` is "se" or "std" (NA otherwise). std is the population standard
# deviation of each bin over the group's regions, missing values ignored; se
# divides it by the square root of the number of regions with a value.
profile_data <- function(m, average = "mean", spread = c("none", "se", "std")) {
  spread <- match.arg(spread)
  d <- group_means(m, average)
  d$lo <- NA_real_
  d$hi <- NA_real_
  if (spread == "none") return(d)
  k <- 0
  for (i in seq_len(nrow(m$samples))) {
    cols <- sample_columns(m, i)
    for (g in seq_len(nrow(m$groups))) {
      rows <- if (m$groups$n[g] == 0) integer(0) else m$groups$first[g]:m$groups$last[g]
      v <- m$values[rows, cols, drop = FALSE]
      n <- colSums(!is.na(v))
      mu <- colSums(v, na.rm = TRUE) / n
      dev <- sweep(v, 2, mu)
      sd <- sqrt(colSums(dev^2, na.rm = TRUE) / n)
      if (spread == "se") sd <- sd / sqrt(n)
      sd[n == 0] <- NA_real_
      idx <- k + seq_along(cols)
      d$lo[idx] <- d$value[idx] - sd
      d$hi[idx] <- d$value[idx] + sd
      k <- k + length(cols)
    }
  }
  d
}

# y range per matrix column, as data.frame(key, ymin, ymax) in column order,
# from the profiles `d` (profile_data()) the plot draws. heatmaps_scales
# type/sample: profile_ylims() (one range per mark or per column, padded by a
# tenth). shared: one default_ylim() over every curve, on every column. default:
# the same, or with `per_column` each column's own default_ylim(), so a CHH or
# ChIP panel of Profile__ isn't drawn on mCG's range.
profile_limits <- function(m, d, mode = "type", per_column = FALSE) {
  keys <- m$samples$label
  if (mode %in% c("type", "sample")) return(profile_ylims(keys, d, mode))
  if (per_column) {
    y <- vapply(keys, function(k) default_ylim(d[as.character(d$sample) == k, , drop = FALSE]),
                numeric(2))
    return(data.frame(key = keys, ymin = y[1, ], ymax = y[2, ], stringsAsFactors = FALSE,
                      row.names = NULL))
  }
  y <- default_ylim(d)
  data.frame(key = keys, ymin = y[1], ymax = y[2], stringsAsFactors = FALSE)
}

# Region-group strip labels: "label(regions)".
group_strip_labels <- function(m) {
  setNames(paste0(m$groups$label, "(", m$groups$n, ")"), m$groups$label)
}

# x-axis ticks per matrix kind: a tss matrix's reference point is labelled start,
# a tes matrix's end; a regions matrix runs from start to end.
profile_ticks <- function(m, kind = "regions") {
  ref <- if (kind == "tes") "end" else "start"
  matrix_ticks(m, 1, ref_label = ref, start_label = "start", end_label = "end")
}

# The ggplot for long profile data `d` (profile_data() joined with display
# columns). `colour`/`linetype` name columns of d; `colours`/`linetypes` are
# their manual scales (NULL linetypes = all solid). `facet` is a facet_*()
# spec; `limits` is a data.frame with the facet variables plus ymin/ymax:
# every panel spans exactly its own limits (a curve beyond them, which only an
# epicc output --profile-plot-range allows, runs along the edge). They are drawn as
# invisible points with no axis expansion, and the se/std band and the fill are clipped
# to them (fill runs down to the panel's ymin, not to 0), as deeptools applied
# --yMin/--yMax and clipped -- otherwise a band or a 0 baseline would widen
# the axis and two panels of one mark would end up on different scales. The
# curves need no clipping: the limits are their padded range. With NULL limits
# ggplot autoscales and fill runs to the lowest curve value of its own panel
# (the facet variables). `type` is the theme's profile_type.
profile_ggplot <- function(d, th, ticks, colour, colours, linetype = NULL, linetypes = NULL,
                           facet = NULL, limits = NULL, ylab = NULL, type = th$profile_type,
                           show_colour_legend = TRUE, legend_ncol = 1L,
                           colour_title = NULL, linetype_title = NULL) {
  aes_line <- if (is.null(linetype)) {
    aes(x = .data$x, y = .data$value, colour = .data[[colour]], group = .data$.line)
  } else {
    aes(x = .data$x, y = .data$value, colour = .data[[colour]], group = .data$.line,
        linetype = .data[[linetype]])
  }
  d$.line <- interaction(d$sample, d$group, drop = TRUE)
  if (!is.null(limits)) {
    by <- setdiff(intersect(names(limits), names(d)), c("ymin", "ymax"))
    if (length(by) == 0) stop("profile limits share no facet variable with the data")
    row_key <- function(x) do.call(paste, c(lapply(x[by], as.character), sep = "\r"))
    i <- match(row_key(d), row_key(limits))
    if (anyNA(i)) stop("profile data rows without limits")
    lo <- limits$ymin[i]; hi <- limits$ymax[i]
    # A panel spans exactly its limits. Computed limits cover the curves; an
    # epicc output --profile-plot-range may not, and ggplot would widen the axis for
    # a curve beyond it, so such a curve runs along the panel's edge (as a
    # heatmap clamps its colours).
    d$value <- pmin(pmax(d$value, lo), hi)
    d$base <- lo
    d$lo <- pmin(pmax(d$lo, lo), hi)
    d$hi <- pmin(pmax(d$hi, lo), hi)
  } else {
    # Each panel autoscales (free_y), so its fill runs to its own lowest value.
    by <- if (is.null(facet)) character(0) else intersect(names(facet$params$facets), names(d))
    panel <- if (length(by)) do.call(paste, c(lapply(d[by], as.character), sep = "\r"))
             else rep("", nrow(d))
    base <- tapply(d$value, panel, function(v) if (all(is.na(v))) 0 else min(v, na.rm = TRUE))
    d$base <- unname(base[panel])
  }
  p <- ggplot(d)
  if (type == "fill") {
    p <- p + geom_ribbon(aes(x = .data$x, ymin = .data$base, ymax = .data$value,
                             fill = .data[[colour]], group = .data$.line),
                         alpha = 0.35, na.rm = TRUE, show.legend = FALSE)
  } else if (type %in% c("se", "std")) {
    p <- p + geom_ribbon(aes(x = .data$x, ymin = .data$lo, ymax = .data$hi,
                             fill = .data[[colour]], group = .data$.line),
                         alpha = 0.25, na.rm = TRUE, show.legend = FALSE)
  }
  p <- p + geom_line(aes_line, linewidth = th$line_width, na.rm = TRUE)
  if (!is.null(limits)) {
    lim <- rbind(transform(limits, y = limits$ymin), transform(limits, y = limits$ymax))
    lim <- lim[!is.na(lim$y), , drop = FALSE]
    p <- p + geom_blank(data = lim, aes(y = .data$y))
  }
  p <- p +
    scale_colour_manual(values = colours, name = colour_title,
                        guide = if (show_colour_legend) guide_legend(ncol = legend_ncol, order = 1)
                                else "none") +
    scale_fill_manual(values = colours, guide = "none") +
    # A little room at each end so the end ticks of neighbouring panels
    # ("1.0Kb" | "-1.0") do not run into each other.
    scale_x_continuous(breaks = ticks$x, labels = ticks$label, expand = expansion(mult = 0.04)) +
    scale_y_continuous(expand = if (is.null(limits)) waiver() else c(0, 0)) +
    labs(x = NULL, y = ylab) +
    epicc_ggtheme(th)
  if (!is.null(linetype)) {
    p <- p + scale_linetype_manual(values = linetypes, name = linetype_title,
                                   guide = guide_legend(ncol = legend_ncol, order = 2))
  }
  if (!is.null(facet)) p <- p + facet
  p
}

# The display table a plot rule writes through matrix_sample_labels.py: one
# row per matrix column in plot order (plot_order; the R scripts move the
# matrix's samples to it with order_samples): key, label, colour, track,
# series, the data type (heatmap colours and interpolation), the row of
# Profile__ panels it goes in (its mark, or its sample under group_by:
# sample), the colour and dash legend names of the line-per-column profiles
# (colour_label: the sample, dash_label: the mark; blank = one mark), and the
# epicc output --heatmap-plot-range (heatmap_min, heatmap_max: the colour
# scale) and --profile-plot-range (profile_min, profile_max: the y axis of
# metaplots and of the profiles above heatmap columns) of the column; blank =
# none. strsplit drops trailing blanks, so each row is padded.
read_display_table <- function(path) {
  cols <- c("key", "label", "colour", "track", "series", "type", "row",
            "colour_label", "dash_label", "heatmap_min", "heatmap_max",
            "profile_min", "profile_max")
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  f <- strsplit(lines, "\t", fixed = FALSE)
  f <- lapply(f, function(x) c(x, rep("", length(cols)))[seq_along(cols)])
  d <- as.data.frame(do.call(rbind, f), stringsAsFactors = FALSE)
  if (nrow(d) == 0) d <- as.data.frame(matrix(character(0), 0, length(cols)), stringsAsFactors = FALSE)
  names(d) <- cols
  for (k in c("heatmap_min", "heatmap_max", "profile_min", "profile_max")) {
    d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
  }
  d
}

# Join display rows (one per matrix column in plot order, from
# matrix_sample_labels.py) onto profile data.
.with_display <- function(d, display) {
  i <- match(as.character(d$sample), display$key)
  if (anyNA(i)) stop("No display row for column(s) ",
                     paste(unique(as.character(d$sample)[is.na(i)]), collapse = ", "))
  d$label <- factor(display$label[i], levels = unique(display$label))
  d$colour <- display$colour[i]
  d$track <- display$track[i]
  d$series <- factor(display$series[i], levels = unique(display$series))
  d$colour_label <- factor(display$colour_label[i], levels = unique(display$colour_label))
  d$dash_label <- factor(display$dash_label[i], levels = unique(display$dash_label))
  d
}

.check_display <- function(m, display) {
  if (!identical(as.character(display$key), as.character(m$samples$label))) {
    stop("Display rows do not match the matrix columns (want ",
         paste(m$samples$label, collapse = ", "), ")")
  }
}

# --- epicc output --profile-plot-range -------------------------------------------

# The y limits (data.frame key, ymin, ymax) with each column that has a
# --profile-plot-range on that range instead.
apply_ranges <- function(limits, display) {
  i <- match(limits$key, display$key)
  set <- !is.na(i) & !is.na(display$profile_min[i])
  limits$ymin[set] <- display$profile_min[i[set]]
  limits$ymax[set] <- display$profile_max[i[set]]
  limits
}

# The range of a panel drawing the columns `keys`: NULL when none has a
# --profile-plot-range; else the span of the ranges given, widened to the
# range the panel's other columns take (`own`, a function of their keys), so
# a range set for one mark doesn't flatten the others against an edge.
panel_range <- function(display, keys, own = NULL) {
  r <- display[display$key %in% keys & !is.na(display$profile_min), , drop = FALSE]
  if (nrow(r) == 0) return(NULL)
  y <- c(min(r$profile_min), max(r$profile_max))
  rest <- setdiff(keys, r$key)
  if (length(rest) > 0 && !is.null(own)) {
    o <- own(rest)
    if (length(o) == 2 && all(is.finite(o))) y <- c(min(y[1], o[1]), max(y[2], o[2]))
  }
  y
}

# `own` for panel_range: the shared limits of some columns, or the range of
# their curves (heatmaps_scales: default); NA when those curves hold no value
# (default_ylim would give 0-1), so empty columns don't widen a panel.
.limits_of <- function(limits) function(keys) shared_ylim(limits[limits$key %in% keys, , drop = FALSE])
.curves_of <- function(d) function(keys) {
  p <- d[d$sample %in% keys, , drop = FALSE]
  if (!any(is.finite(p$value))) return(c(NA_real_, NA_real_))
  default_ylim(p)
}

# Whether lines of one mark share their sample's colour: replicates under
# plot_allreps without shades (plot_colours.py), whose dash_label then names
# the replicate too (legend_labels).
.replicates_share_colour <- function(display) {
  any(duplicated(paste(column_marks(as.character(display$key)), display$colour_label)))
}

# Colours of the colour legend: one per colour_label, the colour of its first
# column (lines of one sample share it).
.legend_colours <- function(display) {
  cl <- unique(display$colour_label)
  setNames(display$colour[match(cl, display$colour_label)], cl)
}

# The keys of each row of Profile__ panels: the display's `row` (mark or
# sample, as plot_order.group_by says) in plot order, wrapped at `per_row`.
profile_rows <- function(display, per_row) {
  per_row <- max(1L, as.integer(per_row))
  rows <- display$row
  out <- list()
  for (r in unique(rows)) {
    keys <- display$key[rows == r]
    out <- c(out, split(keys, ceiling(seq_along(keys) / per_row)))
  }
  unname(out)
}

# Profile__: a panel per matrix column (titled with its label, drawn in its
# colour), a line per region group (told apart by dash pattern), each panel on
# its own y range from `limits` (profile_limits()), or its --profile-plot-range. Panels
# come in rows: one per mark (plot_order.group_by: mark) or per sample
# (group_by: sample), the display's `row`, in plot order, a row wrapped at the
# theme's profile_panels_per_row; a short row keeps the panel width.
plot_profile_per_column <- function(m, display, th, limits, average = "mean", kind = "regions",
                                    ylab = NULL, data = NULL) {
  .check_display(m, display)
  limits <- apply_ranges(limits, display)
  d <- .with_display(data %||% profile_data(m, average, .spread(th)), display)
  strips <- group_strip_labels(m)
  d$region <- factor(strips[as.character(d$group)], levels = strips)
  panel_labels <- setNames(display$label, display$key)
  cols <- setNames(display$colour, display$key)
  d$colkey <- as.character(d$sample)
  nreg <- length(strips)
  dashes <- epicc_dash_map(th, strips, "region groups")
  rows <- profile_rows(display, th$profile_panels_per_row)
  ncol <- max(lengths(rows))
  ticks <- profile_ticks(m, kind)
  plots <- lapply(rows, function(keys) {
    # A label can repeat when two keys share one (it shouldn't:
    # check_unique_labels); facet on the key and show the label.
    dk <- d[as.character(d$sample) %in% keys, , drop = FALSE]
    dk$panel <- factor(as.character(dk$sample), levels = keys)
    i <- match(keys, limits$key)
    lim <- data.frame(panel = factor(keys, levels = keys),
                      ymin = limits$ymin[i], ymax = limits$ymax[i])
    p <- profile_ggplot(
      dk, th, ticks, colour = "colkey", colours = cols[keys],
      linetype = if (nreg > 1) "region" else NULL, linetypes = dashes,
      facet = facet_wrap(vars(.data$panel), nrow = 1, scales = "free_y",
                         labeller = as_labeller(panel_labels)),
      limits = if (anyNA(lim$ymin)) NULL else lim, ylab = ylab, show_colour_legend = FALSE)
    if (nreg == 1) p <- p + theme(legend.position = "none")
    p
  })
  # A short row is padded with an empty area, so its panels keep the width
  # of the others'.
  padded <- lapply(plots, function(p) {
    n <- length(unique(p$data$panel))
    if (n < ncol) p + plot_spacer() + plot_layout(widths = c(n, ncol - n)) else p
  })
  fig <- wrap_plots(padded, ncol = 1) + plot_layout(guides = "collect")
  legend_w <- if (nreg > 1) epicc_legend_width(th, strips) else 0
  # `rows`: each row's ggplot on its own, for code that inspects the panels.
  list(plot = fig, rows = plots,
       width = th$panel_width * ncol + legend_w,
       height = th$panel_height * length(rows) + 0.6)
}

# Profile_pergroup__ (non-mC): a panel per region group, a line per matrix
# column. Colour names the sample (colour_label: the sample's colour, a shade
# per replicate under plot_allreps), dash the mark (dash_label: the same
# pattern for a mark in every sample, so a sample without one mark doesn't
# shift the others). Every panel on one y range: the lowest ymin and highest
# ymax over the columns (shared_ylim()); with a --profile-plot-range, the
# ranges given joined with the other columns' limits (panel_range).
plot_profile_per_group <- function(m, display, th, limits, average = "mean", kind = "regions",
                                   ylab = NULL, data = NULL) {
  .check_display(m, display)
  d <- .with_display(data %||% profile_data(m, average, .spread(th)), display)
  strips <- group_strip_labels(m)
  d$region <- factor(strips[as.character(d$group)], levels = strips)
  cols <- .legend_colours(display)
  dash_values <- unique(display$dash_label)
  use_dash <- length(dash_values) > 1
  dashes <- if (use_dash) epicc_dash_map(th, dash_values) else NULL
  ncol_leg <- epicc_legend_ncol(th, max(length(cols), length(dash_values)))
  y <- panel_range(display, display$key, .limits_of(limits)) %||% shared_ylim(limits)
  lim <- data.frame(region = factor(strips, levels = strips), ymin = y[1], ymax = y[2])
  p <- profile_ggplot(
    d, th, profile_ticks(m, kind), colour = "colour_label", colours = cols,
    linetype = if (use_dash) "dash_label" else NULL, linetypes = dashes,
    facet = facet_wrap(vars(.data$region), nrow = 1),
    limits = if (anyNA(y)) NULL else lim, ylab = ylab, legend_ncol = ncol_leg,
    colour_title = if (use_dash) "sample" else NULL,
    linetype_title = if (.replicates_share_colour(display)) "mark, replicate" else "mark")
  legend_labels <- c(names(cols), if (use_dash) dash_values)
  n_legend <- length(cols) + if (use_dash) length(dash_values) + 1 else 0
  list(plot = p,
       width = th$panel_width * length(strips) + epicc_legend_width(th, legend_labels, ncol_leg),
       height = max(th$panel_height + 0.6, epicc_legend_height(th, n_legend)))
}

# Profile_permark__: a panel per mark (the key's last field: an IP_target,
# ATAC, RNAseq_plus, sRNA_24nt, mCG -- every mark of the all env, each mC
# context included, on its own), a line per sample in its colour (a shade per
# replicate under plot_allreps), region groups told apart by dash. Each panel
# spans its mark's columns: their shared limits (heatmaps_scales type or
# sample), their curves' own range (default; ggplot's 5% margins), or the
# span of their --profile-plot-range values joined with the others' range.
plot_profile_per_mark <- function(m, display, th, limits, average = "mean", kind = "regions",
                                  ylab = NULL, use_limits = TRUE, data = NULL) {
  .check_display(m, display)
  d <- .with_display(data %||% profile_data(m, average, .spread(th)), display)
  marks <- column_marks(as.character(display$key))
  panels <- unique(marks)
  d$mark <- factor(column_marks(as.character(d$sample)), levels = panels)
  strips <- group_strip_labels(m)
  d$region <- factor(strips[as.character(d$group)], levels = strips)
  nreg <- length(strips)
  cols <- .legend_colours(display)
  # Dash: the region group; with replicates that share their sample's colour
  # (no shades), the replicate too -- dash_label without its mark -- so no
  # two lines of a panel look alike.
  reps <- .replicates_share_colour(display)
  if (reps) {
    rep_of <- as.character(d$dash_label)
    pre <- paste0(as.character(d$mark), "_")
    rep_of <- ifelse(startsWith(rep_of, pre), substring(rep_of, nchar(pre) + 1), rep_of)
    line <- if (nreg > 1) paste(d$region, rep_of, sep = ", ") else rep_of
    d$line <- factor(line, levels = unique(line))
    line_values <- levels(d$line)
    linetype <- "line"
    line_title <- if (nreg > 1) "regions, replicate" else "replicate"
  } else {
    line_values <- if (nreg > 1) strips else character(0)
    linetype <- if (nreg > 1) "region" else NULL
    line_title <- "regions"
  }
  nline <- length(line_values)
  dashes <- if (nline > 0) epicc_dash_map(th, line_values, "region groups and replicates") else NULL
  lim <- do.call(rbind, lapply(panels, function(mk) {
    keys <- display$key[marks == mk]
    own <- if (use_limits) .limits_of(limits) else .curves_of(d)
    y <- panel_range(display, keys, own) %||% own(keys)
    data.frame(mark = factor(mk, levels = panels), ymin = y[1], ymax = y[2])
  }))
  if (anyNA(lim$ymin)) lim <- NULL
  per_row <- max(1L, as.integer(th$profile_panels_per_row))
  ncol <- min(length(panels), per_row)
  nrow <- ceiling(length(panels) / ncol)
  legend_labels <- c(names(cols), line_values)
  ncol_leg <- epicc_legend_ncol(th, max(length(cols), nline))
  p <- profile_ggplot(
    d, th, profile_ticks(m, kind), colour = "colour_label", colours = cols,
    linetype = linetype, linetypes = dashes,
    facet = facet_wrap(vars(.data$mark), ncol = ncol, scales = "free_y"),
    limits = lim, ylab = ylab, legend_ncol = ncol_leg,
    colour_title = if (nline > 0) "sample" else NULL, linetype_title = line_title)
  list(plot = p,
       width = th$panel_width * ncol + epicc_legend_width(th, legend_labels, ncol_leg),
       height = max(th$panel_height * nrow + 0.6,
                    epicc_legend_height(th, length(cols) + if (nline > 0) nline + 1 else 0)))
}

# Profile_pergroup__ for mC and all: matrix columns are sample x mark (the
# key's last field: the context for mC), so a panel per mark (CG | CHG | CHH
# in one row, a row per region group), a line per series (the label without
# its mark) in its display colour. Each panel spans the shared range of that
# mark's columns, so mCHH or a ChIP mark is never drawn on mCG's range.
plot_profile_by_context <- function(m, display, th, limits, average = "mean", kind = "regions",
                                    ylab = NULL, use_limits = TRUE, data = NULL) {
  .check_display(m, display)
  if (any(is.na(display$series) | display$series == "")) {
    stop("Display rows need a series name for every column")
  }
  d <- .with_display(data %||% profile_data(m, average, .spread(th)), display)
  marks <- column_marks(as.character(display$key))
  contexts <- unique(marks)
  d$context <- factor(column_marks(as.character(d$sample)), levels = contexts)
  strips <- group_strip_labels(m)
  d$region <- factor(strips[as.character(d$group)], levels = strips)
  # Each panel is one mark, so the legend names each sample once, by colour
  # (colour_label). A dash only where lines of a panel share a colour
  # (replicates without shades, or two assays of one mark): dash_label without
  # its mark. Colouring by series named a sample once per assay (WT_ChIP,
  # WT, WT_WGBS), with a dash legend of the same names.
  cols <- .legend_colours(display)
  reps <- .replicates_share_colour(display)
  if (reps) {
    line <- as.character(d$dash_label)
    pre <- paste0(as.character(d$context), "_")
    line <- ifelse(startsWith(line, pre), substring(line, nchar(pre) + 1), line)
    d$line <- factor(line, levels = unique(line))
    line_values <- levels(d$line)
    dashes <- epicc_dash_map(th, line_values, "lines sharing a colour")
  } else {
    line_values <- character(0)
    dashes <- NULL
  }
  series <- c(names(cols), line_values)
  ncol_leg <- epicc_legend_ncol(th, max(length(cols), length(line_values)))
  if (use_limits) {
    lim <- do.call(rbind, lapply(contexts, function(ctx) {
      keys <- display$key[marks == ctx]
      y <- panel_range(display, keys, .limits_of(limits)) %||% .limits_of(limits)(keys)
      data.frame(context = factor(ctx, levels = contexts), ymin = y[1], ymax = y[2])
    }))
    lim <- merge(lim, data.frame(region = factor(strips, levels = strips)))
  } else {
    # heatmaps_scales: default: each panel on its own curves' range with
    # ggplot's 5% margins, as the autoscaled plot had it -- spelled out so a
    # band or fill is clipped to it like everywhere else. A --profile-plot-range
    # still wins.
    lim <- do.call(rbind, lapply(split(d, list(d$region, d$context), drop = TRUE), function(p) {
      ctx <- as.character(p$context[1])
      y <- panel_range(display, display$key[marks == ctx], .curves_of(p)) %||% default_ylim(p)
      data.frame(region = p$region[1], context = p$context[1], ymin = y[1], ymax = y[2])
    }))
  }
  if (anyNA(lim$ymin)) lim <- NULL
  # Contexts sit at very different levels (CG tens of percent, CHH a few), so
  # each panel gets its own y-axis.
  facet <- if (length(strips) > 1) {
    facet_wrap(vars(.data$region, .data$context), ncol = length(contexts), scales = "free_y")
  } else {
    facet_wrap(vars(.data$context), nrow = 1, scales = "free_y")
  }
  p <- profile_ggplot(
    d, th, profile_ticks(m, kind), colour = "colour_label", colours = cols,
    linetype = if (reps) "line" else NULL, linetypes = dashes, facet = facet, limits = lim,
    ylab = ylab, legend_ncol = ncol_leg,
    colour_title = if (reps) "sample" else NULL, linetype_title = if (reps) "line" else NULL)
  list(plot = p,
       width = th$panel_width * length(contexts) + epicc_legend_width(th, series, ncol_leg),
       height = max(th$panel_height * length(strips) + 0.6,
                    epicc_legend_height(th, length(cols) + if (reps) length(line_values) + 1 else 0)))
}

.spread <- function(th) {
  if (th$profile_type %in% c("se", "std")) th$profile_type else "none"
}
