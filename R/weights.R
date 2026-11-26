#' Community weights of each taxon in each sample
#'
#' Turns raw abundances into the weights used by [cwm()] and
#' [taxa_distance()]. Weights can be based on abundance (for example, cell
#' counts) or on biomass (abundance times a size such as cell volume), and
#' expressed as relative values or as their square root (Hellinger,
#' Legendre and Gallagher 2001), which reduces the influence of a few
#' dominant taxa.
#'
#' @param comm Long tibble with one row per sample and taxon and the columns
#'   `sample`, `taxon` and `abundance`. Absent taxa can be rows with zero or
#'   be omitted.
#' @param by `"abundance"` to weight by abundance, `"biomass"` to weight by
#'   abundance times `sizes$size`.
#' @param transform `"hellinger"` (square root of relative values) or
#'   `"relative"`.
#' @param sizes Tibble with columns `taxon` and `size`, required when
#'   `by = "biomass"`. Sizes are usually mean cell volumes from a trait
#'   database; see the robustness section of the vignette for how much an
#'   error in them matters.
#'
#' @return Tibble with columns `sample`, `taxon` and `w`, with the attribute
#'   `transform`.
#' @references Legendre P, Gallagher ED (2001) Ecologically meaningful
#'   transformations for ordination of species data. Oecologia 129: 271-280.
#' @export
#' @examples
#' w <- community_weights(shift_example$comm)
#' w_bio <- community_weights(shift_example$comm, by = "biomass", sizes = shift_example$sizes)
community_weights <- function(comm, by = c("abundance", "biomass"),
                              transform = c("hellinger", "relative"), sizes = NULL) {
  by <- match.arg(by)
  transform <- match.arg(transform)
  check_columns(comm, c("sample", "taxon", "abundance"), "comm")
  x <- dplyr::select(comm, "sample", "taxon", "abundance")

  if (by == "biomass") {
    if (is.null(sizes)) stop("`sizes` is needed when by = \"biomass\".", call. = FALSE)
    check_columns(sizes, c("taxon", "size"), "sizes")
    missing <- setdiff(unique(x$taxon), sizes$taxon)
    if (length(missing)) stop("No size for: ", paste(missing, collapse = ", "), call. = FALSE)
    x <- x %>%
      dplyr::left_join(dplyr::select(sizes, "taxon", "size"), by = "taxon") %>%
      dplyr::mutate(abundance = .data$abundance * .data$size) %>%
      dplyr::select(-"size")
  }

  out <- x %>%
    dplyr::group_by(.data$sample) %>%
    dplyr::mutate(w = .data$abundance / sum(.data$abundance)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(w = if (transform == "hellinger") sqrt(.data$w) else .data$w,
                  w = dplyr::if_else(is.na(.data$w), 0, .data$w)) %>%   # a sample summing 0
    dplyr::select("sample", "taxon", "w")
  attr(out, "transform") <- transform
  out
}
