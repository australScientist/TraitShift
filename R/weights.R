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
  by        <- match.arg(by)
  transform <- match.arg(transform)
  check_columns(comm, c("sample", "taxon", "abundance"), "comm")

  amounts <- comm %>%
    select(sample, taxon, abundance)

  # Biomass weighting: the amount of each taxon is its abundance times its size
  if (by == "biomass") {
    if (is.null(sizes)) {
      stop("`sizes` is needed when by = \"biomass\".", call. = FALSE)
    }
    check_columns(sizes, c("taxon", "size"), "sizes")
    taxa_without_size <- setdiff(unique(amounts$taxon), sizes$taxon)
    if (length(taxa_without_size) > 0) {
      stop("No size for: ", paste(taxa_without_size, collapse = ", "), call. = FALSE)
    }
    amounts <- amounts %>%
      left_join(select(sizes, taxon, size), by = "taxon") %>%
      mutate(abundance = abundance * size) %>%
      select(-size)
  }

  weights <- amounts %>%
    # relative amount of each taxon within its sample
    group_by(sample) %>%
    mutate(w = abundance / sum(abundance)) %>%
    ungroup() %>%
    # Hellinger: square root of the relative amount
    mutate(w = if (transform == "hellinger") sqrt(w) else w,
           # a sample whose amounts sum to zero gives 0/0 = NaN; treat it as all zeros
           w = if_else(is.na(w), 0, w)) %>%
    select(sample, taxon, w)

  attr(weights, "transform") <- transform
  weights
}
