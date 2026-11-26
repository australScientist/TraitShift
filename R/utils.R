# Internal helpers ---------------------------------------------------------

check_columns <- function(x, cols, name) {
  missing <- setdiff(cols, names(x))
  if (length(missing)) {
    stop("`", name, "` needs the column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(x)
}

# Labels of a dist object or a matrix, as character
row_labels <- function(d) {
  lab <- if (inherits(d, "dist")) attr(d, "Labels") else rownames(d)
  if (is.null(lab)) stop("The distance object has no sample labels. ",
                         "Build it with trait_distance() or taxa_distance().", call. = FALSE)
  as.character(lab)
}

# Put `samples` in the row order of `d`; add `location` (= unit) if absent
align_samples <- function(d, samples) {
  check_columns(samples, c("sample", "date", "unit"), "samples")
  if (!inherits(samples$date, "Date")) stop("`samples$date` must be a Date.", call. = FALSE)
  if (!"location" %in% names(samples)) samples$location <- samples$unit
  lab <- row_labels(d)
  i <- match(lab, as.character(samples$sample))
  if (anyNA(i)) stop("Some samples in the distance object are not in `samples`: ",
                     paste(utils::head(lab[is.na(i)]), collapse = ", "), call. = FALSE)
  samples[i, ]
}

# Accept a single distance or a named list of distances
as_dist_list <- function(d) {
  if (inherits(d, "dist") || is.matrix(d)) d <- list(descriptor = d)
  if (is.null(names(d)) || any(names(d) == "")) names(d) <- paste0("descriptor_", seq_along(d))
  d
}

squared <- function(d) as.matrix(d)^2

# Permutation p-value with the +1 correction (Phipson and Smyth 2010)
perm_p <- function(null, obs) (sum(null >= obs) + 1) / (length(null) + 1)
