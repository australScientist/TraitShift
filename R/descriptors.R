#' Community-weighted mean traits
#'
#' Computes, for each sample, the mean of each trait across taxa weighted by
#' the community weights. Binary traits (coded 0/1) give the weighted
#' proportion of the community that has the trait, not the trait of the
#' dominant taxon. A taxon without a value for a trait is left out of that
#' trait only.
#'
#' @param weights Output of [community_weights()].
#' @param traits Tibble with a `taxon` column and one numeric column per
#'   trait. Log-transform skewed traits (such as volume) before.
#' @param binary Names of the binary traits. Binary traits are not
#'   standardized by [trait_distance()]. By default, columns whose non-missing
#'   values are all 0 or 1. Declare them explicitly when a binary species
#'   trait has been averaged to a fraction at genus level (for example, 0.5
#'   when half of the species have flagella).
#'
#' @return Tibble with a `sample` column and one column per trait, ordered by
#'   sample, with the attribute `continuous` (names of the non-binary traits).
#' @export
#' @examples
#' w <- community_weights(shift_example$comm)
#' cwm(w, shift_example$traits)
cwm <- function(weights, traits, binary = NULL) {
  check_columns(weights, c("sample", "taxon", "w"), "weights")
  check_columns(traits, "taxon", "traits")
  trait_names <- setdiff(names(traits), "taxon")
  binary <- binary %||% trait_names[purrr::map_lgl(traits[trait_names],
                                                   ~ all(stats::na.omit(.x) %in% c(0, 1)))]
  if (length(setdiff(binary, trait_names))) stop("Unknown binary trait(s): ",
    paste(setdiff(binary, trait_names), collapse = ", "), call. = FALSE)
  out <- weights %>%
    dplyr::left_join(
      tidyr::pivot_longer(traits, -"taxon", names_to = "trait", values_to = "value"),
      by = "taxon", relationship = "many-to-many") %>%
    dplyr::filter(!is.na(.data$value)) %>%
    dplyr::group_by(.data$sample, .data$trait) %>%
    dplyr::summarise(value = stats::weighted.mean(.data$value, .data$w), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = "trait", values_from = "value") %>%
    dplyr::arrange(.data$sample) %>%
    dplyr::select("sample", dplyr::all_of(trait_names))
  attr(out, "continuous") <- setdiff(trait_names, binary)
  out
}

#' Distance between samples in trait space (Gower)
#'
#' Gower distance between community-weighted means (Gower 1971; Legendre and
#' Legendre 2012). CWM are always numeric (for binary traits they are
#' proportions), so this is the quantitative form of Gower: a Manhattan
#' distance in which each trait is divided by its range and the result is
#' averaged, so every trait weighs the same whatever its units. Standardizing
#' the continuous traits first does not change the distance; it is kept only
#' for reproducibility. If a categorical trait is coded as several columns
#' that sum to one, it will weigh more than once (see de Bello et al. 2021).
#'
#' @param cwm_tbl Output of [cwm()].
#' @param continuous Names of the continuous traits to standardize. By
#'   default, the ones recorded by [cwm()].
#' @return A `dist` object labelled with the sample identifiers.
#' @references Gower JC (1971) A general coefficient of similarity and some of
#'   its properties. Biometrics 27: 857-871.
#' @export
trait_distance <- function(cwm_tbl, continuous = attr(cwm_tbl, "continuous")) {
  check_columns(cwm_tbl, "sample", "cwm_tbl")
  m <- cwm_tbl %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(continuous), ~ as.vector(scale(.x))))
  d <- vegan::vegdist(dplyr::select(m, -"sample"), method = "gower", na.rm = TRUE)
  attr(d, "Labels") <- as.character(m$sample)
  d
}

#' Distance between samples in taxonomic composition (Hellinger)
#'
#' Euclidean distance between Hellinger-transformed relative abundances
#' (Legendre and Gallagher 2001), at the level of taxa or of groups of taxa
#' (for example, classes).
#'
#' @param weights Output of [community_weights()], Hellinger or relative.
#' @param groups Optional tibble with columns `taxon` and `group` to aggregate
#'   taxa before computing distances.
#' @return A `dist` object labelled with the sample identifiers.
#' @export
#' @examples
#' w <- community_weights(shift_example$comm)
#' d_taxa <- taxa_distance(w)
taxa_distance <- function(weights, groups = NULL) {
  check_columns(weights, c("sample", "taxon", "w"), "weights")
  transform <- attr(weights, "transform") %||% "hellinger"
  x <- dplyr::mutate(weights, rel = if (transform == "hellinger") .data$w^2 else .data$w)
  if (!is.null(groups)) {
    check_columns(groups, c("taxon", "group"), "groups")
    x <- x %>% dplyr::left_join(dplyr::select(groups, "taxon", "group"), by = "taxon") %>%
      dplyr::mutate(taxon = .data$group)
  }
  m <- x %>%
    dplyr::group_by(.data$sample, .data$taxon) %>%
    dplyr::summarise(rel = sum(.data$rel), .groups = "drop") %>%
    dplyr::group_by(.data$sample) %>%
    dplyr::mutate(h = sqrt(.data$rel / sum(.data$rel))) %>%
    dplyr::ungroup() %>%
    dplyr::select("sample", "taxon", "h") %>%
    tidyr::pivot_wider(names_from = "taxon", values_from = "h", values_fill = 0) %>%
    dplyr::arrange(.data$sample)
  d <- stats::dist(dplyr::select(m, -"sample"))
  attr(d, "Labels") <- as.character(m$sample)
  d
}

`%||%` <- function(a, b) if (is.null(a)) b else a
