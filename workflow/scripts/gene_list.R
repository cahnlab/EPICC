# Gene lists: the target and background files of the GO analysis and of the
# expression plots. Source it from the script's own directory, as deg_common.R.

# A gene list, one gene per line, as a data frame of texts: the gene IDs in the
# first column, named GID, then the file's other tab-delimited columns, named
# by its header when it has one (a first line whose first column is GID), else
# V2, V3, ... Blank and '#' lines are skipped. The quotes around a cell are
# taken off, as is the column of row numbers write.table puts first, which has
# no name in the header; a quote inside a cell is a character as any other.
# read.delim would join the lines after a lone quote, and it takes the number
# of columns from the first five lines, so a label given only further down
# would become a gene.
read_gene_list<-function(path) {
	lines<-readLines(path, warn = FALSE)
	lines<-lines[!grepl("^\\s*(#|$)", lines)]
	fields<-lapply(strsplit(lines, "\t", fixed = TRUE),
	               function(f) sub('^"(.*)"$', "\\1", trimws(f)))
	header<-character(0)
	if ( length(fields) > 0 && fields[[1]][1] == "GID" ) {
		header<-fields[[1]]
		fields<-fields[-1]
		numbered<-lengths(fields) == length(header) + 1 & grepl("^[0-9]+$", vapply(fields, `[`, "", 1))
		if ( all(numbered) ) fields<-lapply(fields, `[`, -1)
	}
	n<-max(1L, length(header), lengths(fields))
	cells<-vapply(fields, function(f) c(f, rep("", n - length(f))), character(n))
	genes<-as.data.frame(matrix(cells, ncol = n, byrow = TRUE), stringsAsFactors = FALSE)
	names(genes)<-paste0("V", seq_len(n))
	named<-which(header != "")
	names(genes)[named]<-header[named]
	names(genes)[1]<-"GID"
	genes
}

# Why the genes of a target list can't be tested against a background, as one
# line naming both files, or NULL when they can: topGO needs genes of the list
# and genes outside it. Without this, an analysis of a list whose IDs the
# annotation doesn't have ended with no result and no error.
target_list_problem<-function(target, background, targetfile, backgroundfile) {
	target<-unique(target)
	background<-unique(background)
	known<-target[target %in% background]
	if ( length(target) == 0 ) {
		return(paste0("The gene list ", targetfile, " has no gene."))
	}
	if ( length(background) == 0 ) {
		return(paste0("The background ", backgroundfile, " has no gene."))
	}
	if ( length(known) == 0 ) {
		return(paste0("No gene of ", targetfile, " (", paste(utils::head(target, 2), collapse = ", "),
		              if (length(target) > 2) ", ...", ") is in the background, ", backgroundfile,
		              " (", paste(utils::head(background, 2), collapse = ", "),
		              if (length(background) > 2) ", ...", "). Give the gene IDs of the genome's annotation."))
	}
	if ( all(background %in% known) ) {
		return(paste0("Every gene of the background, ", backgroundfile, ", is in ", targetfile,
		              ": there is nothing to compare them with. Give a shorter list, or a larger background with --background."))
	}
	NULL
}
