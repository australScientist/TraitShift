# Internal helpers -------------------------------------------------------------------------------
#
# Small functions used by the rest of the package. None of them is exported.

# Stop with a clear message if a table lacks some of the columns a function needs.
check_columns <- function(x, cols, name) {
  missing_cols <- setdiff(cols, names(x))
  if (length(missing_cols) > 0) {
    stop("`", name, "` needs the column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  invisible(x)
}

# Sample labels of a distance object (a `dist` or a square matrix), as character.
row_labels <- function(d) {
  labels <- if (inherits(d, "dist")) attr(d, "Labels") else rownames(d)
  if (is.null(labels)) {
    stop("The distance object has no sample labels. ",
         "Build it with trait_distance() or taxa_distance().", call. = FALSE)
  }
  as.character(labels)
}

# Return `samples` in the same row order as the distance object, so that row i of the
# distance matrix and row i of `samples` describe the same sample. Adds a `location` column
# (equal to `unit`) when the user did not give one.
align_samples <- function(d, samples) {
  check_columns(samples, c("sample", "date", "unit"), "samples")
  if (!inherits(samples$date, "Date")) {
    stop("`samples$date` must be a Date.", call. = FALSE)
  }
  if (!"location" %in% names(samples)) {
    samples <- mutate(samples, location = unit)
  }

  labels      <- row_labels(d)
  row_of_each <- match(labels, as.character(samples$sample))
  if (anyNA(row_of_each)) {
    stop("Some samples in the distance object are not in `samples`: ",
         paste(utils::head(labels[is.na(row_of_each)]), collapse = ", "), call. = FALSE)
  }
  samples[row_of_each, ]
}

# Several functions accept either one distance object or a named list of them (one per
# descriptor). This turns the first case into the second, naming unnamed elements.
as_dist_list <- function(d) {
  if (inherits(d, "dist") || is.matrix(d)) {
    d <- list(descriptor = d)
  }
  if (is.null(names(d)) || any(names(d) == "")) {
    names(d) <- paste0("descriptor_", seq_along(d))
  }
  d
}

# Squared distances as a full matrix. The pseudo-F is computed from squared distances, and
# indexing a matrix (rows and columns of the samples kept) is much faster than rebuilding a
# `dist` object inside the permutation loops.
squared <- function(d) {
  as.matrix(d)^2
}

# Permutation p-value: share of permuted statistics at least as large as the observed one,
# adding the observed value to both counts so that p is never zero (Phipson and Smyth 2010).
perm_p <- function(null, observed) {
  (sum(null >= observed) + 1) / (length(null) + 1)
}

# `a %||% b`: use `a` unless it is NULL, then `b`. Used for optional arguments.
`%||%` <- function(a, b) {
  if (is.null(a)) b else a
}
