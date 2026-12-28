# The order of names in a plot: by number when every one of them is a number
# (time points 0, 5, 10; replicates 1, 2, 10), else alphabetical. The names
# themselves stay text.
name_factor <- function(x) {
  names <- sort(unique(x))
  numbers <- suppressWarnings(as.numeric(names))
  factor(x, levels = if (anyNA(numbers)) names else names[order(numbers)])
}
