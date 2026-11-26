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

  # By default, a trait is binary if all its known values are 0 or 1
  is_zero_one <- function(values) all(stats::na.omit(values) %in% c(0, 1))
  binary <- binary %||% trait_names[map_lgl(traits[trait_names], is_zero_one)]
  unknown <- setdiff(binary, trait_names)
  if (length(unknown) > 0) {
    stop("Unknown binary trait(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }

  # One row per taxon and trait, so that the weighted mean can be computed with group_by()
  traits_long <- traits %>%
    pivot_longer(-taxon, names_to = "trait", values_to = "value")

  cwm_tbl <- weights %>%
    left_join(traits_long, by = "taxon", relationship = "many-to-many") %>%
    filter(!is.na(value)) %>%                          # taxa without the trait are left out
    group_by(sample, trait) %>%
    summarise(value = stats::weighted.mean(value, w), .groups = "drop") %>%
    pivot_wider(names_from = trait, values_from = value) %>%
    arrange(sample) %>%
    select(sample, all_of(trait_names))                # traits in their original order

  attr(cwm_tbl, "continuous") <- setdiff(trait_names, binary)
  cwm_tbl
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

  standardized <- cwm_tbl %>%
    mutate(across(all_of(continuous), ~ as.vector(scale(.x))))   # mean 0, sd 1

  d <- standardized %>%
    select(-sample) %>%
    vegan::vegdist(method = "gower", na.rm = TRUE)
  attr(d, "Labels") <- as.character(standardized$sample)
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

  # Go back to relative amounts (Hellinger weights are their square roots)
  relative <- weights %>%
    mutate(rel = if (transform == "hellinger") w^2 else w)

  # Optionally pool taxa into groups (for example, classes) before computing distances
  if (!is.null(groups)) {
    check_columns(groups, c("taxon", "group"), "groups")
    relative <- relative %>%
      left_join(select(groups, taxon, group), by = "taxon") %>%
      mutate(taxon = group)
  }

  # Hellinger-transformed composition: one row per sample, one column per taxon (or group)
  hellinger_wide <- relative %>%
    group_by(sample, taxon) %>%
    summarise(rel = sum(rel), .groups = "drop") %>%
    group_by(sample) %>%
    mutate(h = sqrt(rel / sum(rel))) %>%
    ungroup() %>%
    select(sample, taxon, h) %>%
    pivot_wider(names_from = taxon, values_from = h, values_fill = 0) %>%
    arrange(sample)

  # Euclidean distance between Hellinger-transformed samples = Hellinger distance
  d <- hellinger_wide %>%
    select(-sample) %>%
    stats::dist()
  attr(d, "Labels") <- as.character(hellinger_wide$sample)
  d
}
