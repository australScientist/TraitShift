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
  shape    <- match.arg(shape)
  currency <- match.arg(currency)
  check_columns(comm, c("sample", "taxon", "abundance"), "comm")
  check_columns(target, c("taxon", "abundance"), "target")
  if (shape == "step" && is.null(after)) {
    stop("`after` is needed for a step.", call. = FALSE)
  }
  if (currency == "biomass" && is.null(sizes)) {
    stop("`sizes` is needed for biomass.", call. = FALSE)
  }

  # How much of the target each sample receives (its own alpha)
  dates <- sort(unique(samples$date[samples$sample %in% comm$sample]))
  alpha_of_sample <- samples %>%
    filter(sample %in% comm$sample) %>%
    transmute(
      sample,
      alpha_s = if (shape == "step") {
        if_else(date > after, alpha, 0)                               # 0 before, alpha after
      } else {
        alpha * (match(date, dates) - 1) / (length(dates) - 1)        # 0 at the first date, alpha at the last
      })

  # Size of each taxon in the mixing currency: 1 for abundance, its size for biomass
  add_size <- function(x) {
    if (currency == "abundance") {
      return(mutate(x, size = 1))
    }
    left_join(x, select(sizes, taxon, size), by = "taxon")
  }

  # Target composition as proportions in the mixing currency
  target_props <- target %>%
    add_size() %>%
    transmute(taxon, q_target = abundance * size) %>%
    mutate(q_target = q_target / sum(q_target))

  all_taxa <- union(unique(comm$taxon), target_props$taxon)

  comm %>%
    complete(sample, taxon = all_taxa, fill = list(abundance = 0)) %>%  # every taxon in every sample
    add_size() %>%
    # background composition as proportions in the mixing currency
    group_by(sample) %>%
    mutate(q = abundance * size / sum(abundance * size)) %>%
    ungroup() %>%
    left_join(alpha_of_sample, by = "sample") %>%
    left_join(target_props, by = "taxon") %>%
    mutate(q_target  = coalesce(q_target, 0),
           q         = (1 - alpha_s) * q + alpha_s * q_target,          # the mixture
           abundance = q / size) %>%                                    # back to abundance
    select(sample, taxon, abundance)
}
