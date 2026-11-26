#' Plant a known shift into a real series
#'
#' Builds a known-truth test without reordering any sample. Each sample keeps
#' its real date, so the temporal autocorrelation, seasonality and any real
#' changes of the background series are preserved; a shift of known size and
#' timing is added on top. The composition of each affected sample is mixed
#' with a target composition: p' = (1 - alpha) p + alpha p_target. If the
#' background is the state after an observed shift and the target is the
#' state before it, `alpha` is the planted shift as a fraction of the observed
#' one.
#'
#' Mixing is done in the currency of the descriptor to be tested: abundance
#' proportions for abundance-weighted descriptors, biomass proportions for
#' biomass-weighted ones (abundances are then recomputed by dividing by size).
#' Otherwise, when the target is dominated by small organisms, a large alpha
#' in abundance barely moves biomass and the comparison is unfair.
#'
#' @param comm Long tibble with `sample`, `taxon`, `abundance` (the background).
#' @param samples Tibble with `sample` and `date`.
#' @param target Tibble with `taxon` and `abundance`: the composition to mix
#'   towards (for example, the mean relative abundances of another period).
#' @param alpha Size of the planted change (0 to 1).
#' @param shape `"step"` (alpha applied to all samples after `after`) or
#'   `"ramp"` (alpha growing linearly from 0 at the first date to `alpha` at
#'   the last).
#' @param after Last date before the planted step (for `shape = "step"`).
#' @param currency `"abundance"` or `"biomass"`.
#' @param sizes Tibble with `taxon` and `size`, required for
#'   `currency = "biomass"`.
#' @return `comm` with mixed relative abundances in `abundance`.
#' @export
plant_shift <- function(comm, samples, target, alpha, shape = c("step", "ramp"),
                        after = NULL, currency = c("abundance", "biomass"), sizes = NULL) {
  shape <- match.arg(shape)
  currency <- match.arg(currency)
  check_columns(comm, c("sample", "taxon", "abundance"), "comm")
  check_columns(target, c("taxon", "abundance"), "target")
  if (shape == "step" && is.null(after)) stop("`after` is needed for a step.", call. = FALSE)
  if (currency == "biomass" && is.null(sizes)) stop("`sizes` is needed for biomass.", call. = FALSE)

  dates <- sort(unique(samples$date[samples$sample %in% comm$sample]))
  a <- samples %>%
    dplyr::filter(.data$sample %in% comm$sample) %>%
    dplyr::transmute(.data$sample,
                     alpha_s = if (shape == "step") dplyr::if_else(.data$date > after, alpha, 0)
                               else alpha * (match(.data$date, dates) - 1) / (length(dates) - 1))

  size_of <- function(x) {
    if (currency == "abundance") return(dplyr::mutate(x, size = 1))
    dplyr::left_join(x, dplyr::select(sizes, "taxon", "size"), by = "taxon")
  }
  tgt <- size_of(target) %>%
    dplyr::transmute(.data$taxon, q_target = .data$abundance * .data$size) %>%
    dplyr::mutate(q_target = .data$q_target / sum(.data$q_target))

  comm %>%
    tidyr::complete(.data$sample, taxon = union(unique(comm$taxon), tgt$taxon),
                    fill = list(abundance = 0)) %>%
    size_of() %>%
    dplyr::group_by(.data$sample) %>%
    dplyr::mutate(q = .data$abundance * .data$size / sum(.data$abundance * .data$size)) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(a, by = "sample") %>%
    dplyr::left_join(tgt, by = "taxon") %>%
    dplyr::mutate(q_target = dplyr::coalesce(.data$q_target, 0),
                  q = (1 - .data$alpha_s) * .data$q + .data$alpha_s * .data$q_target,
                  abundance = .data$q / .data$size) %>%
    dplyr::select("sample", "taxon", "abundance")
}
