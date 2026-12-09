#!/usr/bin/env Rscript

# UpSet plots of sRNA clusters. Arguments:
#   1 merged clusters  2 annotated clusters  3 env  4 types (21nt:...:Others)
#   5 label=type map  6 id=label map  7 output pdf  8 n_intersections (30)
#   9 allreps (True)  10 require_all_reps (False)  11 label=sample map
#     (default: the label without its '_{replicate}', the replicate taken
#     from the id; a Replicate_ID holding '_' needs the map)
# Sets: one per library (allreps) or per sample, replicates pooled (any
# replicate, or every one with require_all_reps). A cluster's size class
# always comes from every library.
# Pages: all classes together; one per class (clusters found only as that
# class); clusters found as several classes, dots coloured by class.

library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexUpset)
library(RColorBrewer)
library(patchwork)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "upset_common.R"))

args = commandArgs(trailingOnly=TRUE)

merged<-read.delim(args[1], header = TRUE)
# one row per cluster (bedtools closest repeats ties)
annotated<-read.delim(args[2], header = TRUE) %>%
	distinct(RegionID, .keep_all = TRUE) %>%
	transmute(ClusterID = RegionID, Category, Distance = abs(Distance) + 1)
env<-args[3]
types<-unlist(strsplit(args[4], ":"))
label_types<-parse_label_types(args[5])
id_labels<-parse_label_types(args[6])
output<-args[7]
n_intersections<-upset_n_intersections(args)
as_flag<-function(x) toupper(x) %in% c("TRUE", "T", "1", "YES")
allreps<-if (length(args) >= 9) as_flag(args[9]) else TRUE
require_all_reps<-if (length(args) >= 10) as_flag(args[10]) else FALSE
merged$Samples<-recode_sample_ids(merged$Samples, id_labels, types)

# library label -> sample label
lib_sample<-if (length(args) >= 11 && nzchar(args[11])) {
	upset_sample_map(args, unname(id_labels))
} else {
	reps<-sub("^.*_", "", sub("__[^_].*$", "", names(id_labels)))
	labs<-unname(id_labels)
	setNames(ifelse(endsWith(labs, paste0("_", reps)), substr(labs, 1, nchar(labs) - nchar(reps) - 1), labs), labs)
}

sampleslist<-unique(unlist(strsplit(as.character(merged$Samples), ",")))
notfound_class<-"Not consistent"

# upset() needs two sets: placeholder pdf otherwise
if (length(sampleslist) < 2) {
	pdf(output, height = 10, width = 10)
	upset_placeholder(paste0(env, " clusters"), if (length(sampleslist) < 1) {
		"No sample has any clusters - UpSet plot skipped"
	} else {
		paste0("Only one sample has clusters (", sampleslist, ") - UpSet plot needs at least two")
	})
	dev.off()
	quit(save = "no", status = 0)
}

# Sets from the library columns '{lib}_{class}': as they are (allreps), or one
# '{sample}_{class}' per sample, set when any replicate (every one with
# require_all) has the cluster as that class. With require_all,
# '{sample}_Not consistent' marks a cluster found in the sample but in no class
# shared by all its replicates (drawn on the mixed-size page only), and
# clusters with no set left are dropped.
build_sets <- function(mat, types, lib_cols, allreps, lib_sample, require_all) {
	base <- c("ClusterID", "Category", "Distance")
	# size classes of each cluster over every library
	raw_present <- sapply(types, function(t) {
		cols <- intersect(lib_cols[[t]], colnames(mat))
		if (length(cols) == 0) rep(FALSE, nrow(mat)) else rowSums(mat[, cols, drop = FALSE]) > 0
	})
	raw_present <- matrix(raw_present, nrow = nrow(mat), dimnames = list(NULL, types))
	if (allreps) {
		return(list(mat = mat[, c(base, unlist(lib_cols, use.names = FALSE)), drop = FALSE],
		            type_cols = lib_cols, notfound = character(0), type_present = raw_present))
	}
	samples <- unique(lib_sample)
	out <- list()
	type_cols <- setNames(rep(list(character(0)), length(types)), types)
	for (t in types) {
		for (s in samples) {
			libcols <- paste0(names(lib_sample)[lib_sample == s], "_", t)
			have <- intersect(libcols, colnames(mat))
			if (length(have) == 0 || (require_all && length(have) < length(libcols))) next
			v <- if (require_all) {
				as.numeric(rowSums(mat[, libcols, drop = FALSE] > 0) == length(libcols))
			} else {
				as.numeric(rowSums(mat[, have, drop = FALSE]) > 0)
			}
			if (any(v > 0)) {
				col <- paste0(s, "_", t)
				out[[col]] <- v
				type_cols[[t]] <- c(type_cols[[t]], col)
			}
		}
	}
	notfound <- character(0)
	for (s in if (require_all) samples else character(0)) {
		libs_s <- names(lib_sample)[lib_sample == s]
		found_cols <- intersect(as.vector(outer(libs_s, types, paste, sep = "_")), colnames(mat))
		found <- if (length(found_cols) > 0) rowSums(mat[, found_cols, drop = FALSE]) > 0 else rep(FALSE, nrow(mat))
		rep_cols <- intersect(paste0(s, "_", types), names(out))
		reproducible <- if (length(rep_cols) > 0) Reduce(`+`, out[rep_cols]) > 0 else rep(FALSE, nrow(mat))
		v <- as.numeric(found & !reproducible)
		if (any(v > 0)) {
			col <- paste0(s, "_", notfound_class)
			out[[col]] <- v
			notfound <- c(notfound, col)
		}
	}
	m <- cbind(mat[, base, drop = FALSE], as.data.frame(out, check.names = FALSE))
	keep <- rowSums(m[, unlist(type_cols, use.names = FALSE), drop = FALSE]) > 0
	list(mat = m[keep, , drop = FALSE], type_cols = type_cols, notfound = notfound,
	     type_present = raw_present[keep, , drop = FALSE])
}

mat<-separate_rows(merged, Samples, sep = ",") %>%
	mutate(value=1) %>%
	distinct(ClusterID, Samples, .keep_all = TRUE) %>%
	pivot_wider(names_from = Samples, values_from = value, values_fill = 0) %>%
	merge(annotated, by="ClusterID")
mat$Category<-factor(mat$Category, levels=names(upset_category_colors))

lib_cols<-upset_type_cols(types, label_types, sampleslist)
sets_info<-build_sets(mat, types, lib_cols, allreps, lib_sample, require_all_reps)
mat<-sets_info$mat
type_cols<-sets_info$type_cols
type_present<-sets_info$type_present
n_types<-rowSums(type_present)
all_sets<-unlist(type_cols, use.names = FALSE)
set_class_all<-setNames(rep(types, lengths(type_cols)), all_sets)
mixed<-which(n_types >= 2)
mixed_sets<-c(all_sets, sets_info$notfound)
mixed_class<-c(set_class_all, setNames(rep(notfound_class, length(sets_info$notfound)), sets_info$notfound))

# Okabe-Ito (no yellow, no black), then Dark2
colorlist<-c("#0072B2", "#009E73", "#E69F00", "#D55E00", "#CC79A7", "#56B4E9", brewer.pal(8, "Dark2"))
colmarks<-setNames(colorlist[seq_along(types)], types)
fill_values<-c(colmarks, setNames("grey35", notfound_class), "Multiple sizes"="grey75")

# sample of each set: '{set}_{class}' -> set, then library -> sample
set_samples <- function(sets, set_class = NULL) {
	base <- if (is.null(set_class)) sets else substr(sets, 1, nchar(sets) - nchar(set_class[sets]) - 1)
	setNames(ifelse(base %in% names(lib_sample), lib_sample[base], base), sets)
}

page_subtitle <- function(m, sets) {
	upset_subtitle(nrow(m), upset_count_intersections(m, sets), n_intersections, "clusters",
	               if (allreps) "" else if (require_all_reps) "; per sample: found in all replicates"
	               else "; per sample: found in at least one replicate")
}

violin <- function(fill, values, keys, legend = NA) {
	ggplot(mapping = aes(x=intersection, y=Distance, fill=.data[[fill]])) +
		geom_violin(scale="width", na.rm=TRUE, color = "black", show.legend = legend) +
		scale_y_continuous(trans = "log10",
		                   labels=scales::label_number(accuracy = 1, scale_cut = scales::cut_si("bp"))) +
		scale_fill_manual(values=values[keys], limits=keys, name="Size class")
}

# A class page or the mixed page; with set_class, dots take the set's class colour.
draw_upset_page <- function(m, sets, title, fill_label, set_class = NULL) {
	sets <- sets[colSums(m[, sets, drop = FALSE]) > 0]
	sets <- upset_order_sets(sets, set_class, names(fill_values))
	if (length(sets) < 2) {
		upset_placeholder(title, paste0("Fewer than two sets with clusters (",
		                                nrow(m), " clusters) - UpSet plot skipped"))
		return(invisible())
	}
	m$size_class <- fill_label
	shown <- upset_shown(m, sets, n_intersections)
	ms <- m[shown$keep, , drop = FALSE]
	used <- upset_used_sets(sets, shown$shown)
	queries <- list()
	keys <- fill_label
	if (!is.null(set_class)) {
		queries <- lapply(used, function(s) {
			col <- fill_values[[set_class[[s]]]]
			upset_query(set = s, color = col, fill = col, only_components = c("intersections_matrix"))
		})
		keys <- c(unique(set_class[used]), fill_label)
	}
	keys <- names(fill_values)[names(fill_values) %in% keys]
	p <- upset(ms, sets, name="Cluster",
	      mode='exclusive_intersection',
	      n_intersections=n_intersections,
	      sort_sets=FALSE,
	      height_ratio = upset_matrix_ratio(length(used)),
	      base_annotations = upset_shared_bars("Shared clusters"),
	      annotations = list('Distance to closest gene' = violin("size_class", fill_values, keys, TRUE)),
	      queries = queries,
	      set_sizes = upset_set_size_panel(ms, sets, shown$totals, n_intersections, "Total clusters"),
	      matrix = upset_matrix(),
	      themes = upset_themes(),
	      stripes = upset_sample_bands(upset_drawn_sets(ms, sets, n_intersections),
	                                   set_samples(sets, set_class), set_class))
	print(upset_fit_page(p, length(used), page_h) +
	      plot_annotation(title = title, subtitle = page_subtitle(m, sets)))
}

# page height: the page with the most matrix rows
n_rows_page<-c(upset_n_rows(mat, all_sets, n_intersections),
	sapply(types, function(t) {
		rows<-which(n_types == 1 & type_present[, t])
		if (length(rows) == 0) 0 else upset_n_rows(mat[rows, , drop = FALSE], type_cols[[t]], n_intersections)
	}),
	if (length(mixed) > 0) upset_n_rows(mat[mixed, , drop = FALSE], mixed_sets, n_intersections) else 0)
page_h<-upset_page_height(max(n_rows_page))
pdf(output, height = page_h, width = upset_page_width(n_intersections))

## ---- page 1: all size classes together ------------------------------------

title1<-paste0(env, " clusters: all size classes")
if (length(all_sets) < 2) {
	upset_placeholder(title1, "Fewer than two sets with clusters - UpSet plot skipped")
} else {
	all_sets<-upset_order_sets(all_sets, set_class_all, types)
	shown<-upset_shown(mat, all_sets, n_intersections)
	queries<-upset_type_queries(shown$shown, all_sets, type_cols, colmarks)
	# violin colour: the cluster's size class over all libraries
	mat_all<-mat
	mat_all$exclusive_mark<-ifelse(n_types == 1, types[max.col(type_present, ties.method = "first")], "Multiple sizes")
	mat_all<-mat_all[shown$keep, , drop=FALSE]
	colmarks_mix<-c(colmarks, "Multiple sizes"="grey75")
	keys<-names(colmarks_mix)[names(colmarks_mix) %in% unique(mat_all$exclusive_mark)]
	n_used<-length(upset_used_sets(all_sets, shown$shown))
	plot<-upset(mat_all, all_sets, name="Cluster",
	      mode='exclusive_intersection',
	      n_intersections=n_intersections,
	      sort_sets=FALSE,
	      height_ratio = upset_matrix_ratio(n_used),
	      base_annotations = upset_shared_bars("Shared clusters"),
	      annotations = list('Distance to closest gene' = violin("exclusive_mark", colmarks_mix, keys)),
	      queries = queries,
	      set_sizes = upset_set_size_panel(mat_all, all_sets, shown$totals, n_intersections, "Total clusters"),
	      matrix = upset_matrix(),
	      themes = upset_themes(),
	      stripes = upset_sample_bands(upset_drawn_sets(mat_all, all_sets, n_intersections),
	                                   set_samples(all_sets, set_class_all), set_class_all))
	print(upset_fit_page(plot, n_used, page_h) +
	      plot_annotation(title = title1, subtitle = page_subtitle(mat, all_sets)))
	rm(mat_all, plot, queries)
}

## ---- one page per size class --------------------------------------------

for (t in types) {
	rows<-which(n_types == 1 & type_present[, t])
	cols<-type_cols[[t]]
	title<-paste0(env, " clusters: ", t, " only")
	if (length(rows) == 0 || length(cols) == 0) {
		upset_placeholder(title, paste0("No cluster found only as ", t))
		next
	}
	m<-mat[rows, c("ClusterID", "Category", "Distance", cols), drop = FALSE]
	# '{set}_{class}' -> '{set}'
	colnames(m)<-c("ClusterID", "Category", "Distance", sub(paste0("_", t, "$"), "", cols))
	draw_upset_page(m, colnames(m)[-(1:3)], title, t)
}

## ---- mixed-size clusters ------------------------------------------------

if (length(mixed) > 0) {
	m<-mat[mixed, c("ClusterID", "Category", "Distance", mixed_sets), drop = FALSE]
	draw_upset_page(m, mixed_sets, paste0(env, " clusters with more than one size class"),
	                "Multiple sizes", mixed_class)
}

invisible(dev.off())
