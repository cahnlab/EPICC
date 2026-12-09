# Shared by R_Upset_plot_regions.R (peaks, TSS) and R_Upset_plot_clusters.R (sRNA).

# Parse a "name=value,name=value" map from define_samples_for_upset into a
# named vector (names = the left side): label=type, and sample id=label. Split
# at the last '=': only the left side can carry one, since it is built from
# Levels.
parse_label_types <- function(arg) {
	pairs <- unlist(strsplit(arg, ","))
	setNames(sub("^.*=", "", pairs), sub("=[^=]*$", "", pairs))
}

# Sample columns of each type, looked up rather than pattern-matched: one type
# can be a substring of another (H3K9me / H3K9me2), and the plotting matrix
# also carries annotation columns. Ordered as in sampleslist.
upset_type_cols <- function(types, label_types, sampleslist) {
	cols <- lapply(types, function(t) intersect(sampleslist, names(label_types)[label_types == t]))
	setNames(cols, types)
}

# The merged peak/cluster/TSS file names samples by sample id, so the merge never
# reruns over a label change; swap the ids in its comma-separated Samples column
# for the plot labels. Clusters carry the size class as '{id}_{class}', so with
# `suffixes` (the size classes) such a token maps to '{label}_{class}'. Any id
# not in the map is an error: it means the merged file and the sample sheet
# disagree, and passing it through would plot a stale or unlabelled set.
recode_sample_ids <- function(samples, id_labels, suffixes = NULL) {
	recode <- function(tok) {
		if (tok %in% names(id_labels)) return(id_labels[[tok]])
		for (sfx in suffixes) {
			id <- sub(paste0("_", sfx, "$"), "", tok)
			if (id != tok && id %in% names(id_labels)) return(paste0(id_labels[[id]], "_", sfx))
		}
		NA_character_
	}
	tokens <- strsplit(as.character(samples), ",", fixed = TRUE)
	recoded <- lapply(tokens, function(t) vapply(t, recode, ""))
	unknown <- unique(unlist(mapply(function(t, r) t[is.na(r)], tokens, recoded)))
	if (length(unknown) > 0) {
		stop("Sample id(s) in the merged file with no plot label: ",
		     paste(unknown, collapse = ", "),
		     ". The merged file predates the current sample sheet; delete it to rebuild.")
	}
	vapply(recoded, paste, "", collapse = ",")
}


# The UpSet plots draw the n_intersections largest exclusive intersections
# (every row of the matrix is in exactly one: the set of its sample columns).
# Anything computed over every possible or every observed intersection grows
# far faster than the plot: 2^k colour queries for a type with k columns, and
# ComplexUpset's rows x observed-intersections matrices, which with 30 sRNA
# samples (30 columns per size class, nearly every cluster its own
# combination) ran past 64 GB. upset_shown() finds the shown intersections
# from the data, so the plot is built from their rows only.
#
# Returns: keep (rows in a shown intersection), shown (intersection keys:
# comma-separated column indices into sampleslist; ties at the cutoff are kept,
# so upset() still makes the same pick), totals (clusters per set, over every
# row: the set-size bars).
upset_shown <- function(mat, sampleslist, n_intersections) {
	present <- as.matrix(mat[, sampleslist, drop = FALSE]) > 0
	keys <- apply(present, 1, function(x) paste(which(x), collapse = ","))
	sizes <- sort(table(keys[keys != ""]), decreasing = TRUE)
	shown <- if (length(sizes) == 0) character(0) else
		names(sizes)[sizes >= sizes[[min(n_intersections, length(sizes))]]]
	list(keep = keys %in% shown, shown = shown,
	     totals = setNames(colSums(present), sampleslist))
}

# Colours for the intersection-matrix dots: a shown intersection whose
# samples are all of one type is drawn in that type's colour.
upset_type_queries <- function(shown, sampleslist, type_cols, type_colors) {
	queries <- list()
	for (key in shown) {
		members <- sampleslist[as.integer(strsplit(key, ",", fixed = TRUE)[[1]])]
		for (t in names(type_cols)) {
			if (length(type_cols[[t]]) > 0 && all(members %in% type_cols[[t]])) {
				queries[[length(queries) + 1]] <- ComplexUpset::upset_query(
					intersect = members, color = type_colors[[t]], fill = type_colors[[t]],
					only = TRUE, only_components = c("intersections_matrix"))
				break
			}
		}
	}
	queries
}

# Set-size bars counted over every row, for an upset() given only the shown
# rows (which would count those alone). upset() encodes set names (so a '-' in
# a label can't split an intersection id); its own upset_data() gives the
# encoding, and the sets it keeps (those in a shown intersection).
upset_set_sizes <- function(mat_shown, sampleslist, totals, n_intersections, ylabel) {
	ud <- ComplexUpset::upset_data(mat_shown, sampleslist, mode = "exclusive_intersection",
	                               n_intersections = n_intersections, sort_sets = FALSE,
	                               encode_sets = TRUE)
	enc <- ud$non_sanitized_labels
	bars <- data.frame(group = names(enc)[match(sampleslist, enc)],
	                   size = as.numeric(totals[sampleslist]))
	bars <- bars[bars$group %in% ud$plot_sets_subset, , drop = FALSE]
	ComplexUpset::upset_set_size(geom = ggplot2::geom_blank()) +
		ggplot2::geom_col(data = bars, ggplot2::aes(x = group, y = size), width = 0.6,
		                  inherit.aes = FALSE) +
		ggplot2::ylab(ylabel)
}

# Intersections per page: argument 8 (upset_n_intersections), default 30.
upset_n_intersections <- function(args) {
	if (length(args) < 8 || !nzchar(args[8])) return(30L)
	n <- suppressWarnings(as.integer(args[8]))
	if (!grepl("^[0-9]+$", args[8]) || n < 1 || n > 500)
		stop("upset_n_intersections must be an integer from 1 to 500, got '", args[8], "'")
	n
}

# ---- page style, shared by the UpSet scripts ---------------------------------

# label=sample map (argument 11): which sets are replicates of one sample.
# Without it every set is its own sample.
upset_sample_map <- function(args, labels) {
	if (length(args) < 11 || !nzchar(args[11])) return(setNames(labels, labels))
	m <- parse_label_types(args[11])
	missing <- setdiff(labels, names(m))
	if (length(missing) > 0) stop("No sample for: ", paste(missing, collapse = ", "))
	m
}

# Layout (inches): upset_row_in per matrix row, upset_upper_in for the panels above.
upset_row_in <- 0.16
upset_upper_in <- 7
upset_page_height <- function(n_rows) min(max(upset_upper_in + 1.5 + n_rows * upset_row_in, 10), 150)
upset_page_width <- function(n_intersections) max(12, 4.5 + 0.25 * n_intersections)
upset_matrix_ratio <- function(n_rows) max(0.3, n_rows * upset_row_in / (upset_upper_in / 2))
# Every page is as tall as the tallest: draw at its own height, blank below.
upset_fit_page <- function(p, n_rows, page_h) {
	h <- min(upset_upper_in + 1.5 + n_rows * upset_row_in, page_h)
	if (page_h - h < 0.5) return(p)
	patchwork::wrap_elements(full = p) / patchwork::plot_spacer() +
		patchwork::plot_layout(heights = c(h, page_h - h))
}

upset_placeholder <- function(title, msg) {
	plot.new()
	title(main = title)
	text(0.5, 0.5, msg, cex = 1.3, col = "grey40")
}

# sets in one of the shown intersections (upset_shown()$shown)
upset_used_sets <- function(sets, shown) {
	sets[sort(unique(as.integer(unlist(strsplit(shown, ",", fixed = TRUE)))))]
}
# number of matrix rows a page will draw
upset_n_rows <- function(m, sets, n_intersections) {
	sets <- sets[colSums(m[, sets, drop = FALSE]) > 0]
	if (length(sets) < 2) return(0)
	length(upset_used_sets(sets, upset_shown(m, sets, n_intersections)$shown))
}
# number of non-empty exclusive intersections
upset_count_intersections <- function(m, sets) {
	keys <- do.call(paste0, lapply(m[, sets, drop = FALSE], function(x) as.integer(x > 0)))
	length(unique(keys[grepl("1", keys, fixed = TRUE)]))
}
upset_subtitle <- function(n_rows, n_total, n_intersections, unit, extra = "") {
	paste0(format(n_rows, big.mark = ","), " ", unit, "; ",
	       format(min(n_intersections, n_total), big.mark = ","), " / ",
	       format(n_total, big.mark = ","), " intersections shown", extra)
}

# Matrix rows: by class (in class_order), then natural label order
# (C283 < C3042, replicates together), first on top.
upset_nat_key <- function(x) vapply(x, function(s) {
	m <- gregexpr("[0-9]+", s)
	regmatches(s, m) <- list(formatC(as.numeric(regmatches(s, m)[[1]]), width = 12, flag = "0", format = "d"))
	s
}, "", USE.NAMES = FALSE)
upset_order_sets <- function(sets, set_class = NULL, class_order = NULL) {
	cls <- if (is.null(set_class)) rep(0L, length(sets)) else match(set_class[sets], class_order)
	rev(sets[order(cls, upset_nat_key(sets))])
}

# sets upset() draws, bottom to top
upset_drawn_sets <- function(ms, sets, n_intersections) {
	ud <- ComplexUpset::upset_data(ms, sets, mode = "exclusive_intersection",
	                               n_intersections = n_intersections, sort_sets = FALSE,
	                               encode_sets = TRUE)
	g <- ud$sorted$groups[ud$sorted$groups %in% ud$plot_sets_subset]
	unname(ud$non_sanitized_labels[g])
}
# Matrix bands: 90% of a row high (ComplexUpset's default overlaps rows), one
# band per sample within a class (set_sample, set_class: named by set),
# alternating grey and white from the top.
upset_sample_bands <- function(drawn, set_sample, set_class = NULL) {
	cls <- if (is.null(set_class)) rep("", length(drawn)) else unname(set_class[drawn])
	key <- paste(cls, unname(set_sample[drawn]))
	band <- cumsum(c(TRUE, key[-1] != key[-length(key)]))
	band <- band - band[length(band)]
	ComplexUpset::upset_stripes(
		geom = ggplot2::geom_segment(linewidth = 0.9 * upset_row_in * 72.27 / ggplot2::.pt),
		colors = ifelse(band %% 2 == 0, grDevices::adjustcolor("#9E9A9E", alpha.f = 0.4), "#FFFFFF00"))
}

# The y axis of the "Distance to closest gene" violins: distances are
# |distance| + 1 bp, so 1 bp means the region overlaps the gene. Log10 from
# 1 bp up to at least 10 bp, log breaks, none below 1 bp: when every region
# overlaps a gene (every distance 1), a log axis over a single value spread
# around it, and the SI labels printed 0.95 as "950 mbp".
upset_distance_limits <- function(r) c(1, max(10, r[2], na.rm = TRUE))
upset_distance_breaks <- function(r) {
	b <- scales::breaks_log(n = 6)(upset_distance_limits(r))
	b[b >= 1]
}
upset_distance_scale <- function() {
	ggplot2::scale_y_continuous(trans = "log10", limits = upset_distance_limits,
	                            breaks = upset_distance_breaks,
	                            labels = scales::label_number(accuracy = 1, scale_cut = scales::cut_si("bp")))
}

upset_category_colors <- c("Distal_downstream" = "#B8B5B3", "Terminator" = "#B233FF",
                           "Gene_body" = "#3358FF", "Promoter" = "#FF33E0", "Distal_upstream" = "#2e2e2e")
upset_shared_bars <- function(label) {
	setNames(list(ComplexUpset::intersection_size(counts = FALSE, mapping = ggplot2::aes(fill = Category)) +
	              ggplot2::scale_fill_manual(values = upset_category_colors, name = "Distance category")),
	         label)
}
upset_matrix <- function() {
	ComplexUpset::intersection_matrix(geom = ggplot2::geom_point(shape = "circle", size = 3),
	    segment = ggplot2::geom_segment(linewidth = 1.5),
	    outline_color = list(active = ggplot2::alpha("white", 0), inactive = ggplot2::alpha("white", 0))) +
	    ggplot2::scale_color_manual(values = c("TRUE" = "black", "FALSE" = ggplot2::alpha("white", 0)),
	      labels = c("TRUE" = "yes", "FALSE" = "no"), breaks = c("TRUE", "FALSE"), guide = "none") +
	    ggplot2::theme(axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
}
# dotted guide on every other intersection column
upset_themes <- function() {
	guide <- ggplot2::element_line(color = c("grey45", "#FFFFFF00"), linewidth = 0.45, linetype = "dotted")
	ComplexUpset::upset_modify_themes(list(
		"default" = ggplot2::theme(panel.grid.major.x = guide,
		    axis.ticks.y = ggplot2::element_line(linewidth = grid::unit(0.25, "pt"), color = "#2e2e2e")),
		"intersections_matrix" = ggplot2::theme(panel.grid = ggplot2::element_blank(),
		    panel.grid.major.x = guide, axis.text.y = ggplot2::element_text(size = 8)),
		"overall_sizes" = ggplot2::theme(panel.grid = ggplot2::element_blank(),
		    axis.ticks.x = ggplot2::element_line(linewidth = 0.25, color = "#2e2e2e"))))
}
upset_set_size_panel <- function(ms, sets, totals, n_intersections, ylabel) {
	upset_set_sizes(ms, sets, totals, n_intersections, ylabel) +
		ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45))
}
