# Shared by R_Upset_plot_{peaks,TSS,clusters}.R.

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
