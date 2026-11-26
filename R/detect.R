#' Two-group pseudo-F from squared distances
#'
#' The PERMANOVA statistic for two groups (Anderson 2001), computed directly
#' from the squared distance matrix: total and within-group sums of squares
#' are sums of squared distances divided by twice the group size.
#'
#' @param D2 Square matrix of squared distances.
#' @param group Vector with two distinct values, one per row of `D2`.
#' @return Named numeric vector with `F` and `R2`.
#' @references Anderson MJ (2001) A new method for non-parametric multivariate
#'   analysis of variance. Austral Ecology 26: 32-46.
#' @export
pseudo_f <- function(D2, group) {
  a <- group == group[1]
  N <- length(group)
  SST <- sum(D2) / (2 * N)
  SSW <- sum(D2[a, a]) / (2 * sum(a)) + sum(D2[!a, !a]) / (2 * sum(!a))
  c(F = (SST - SSW) / (SSW / (N - 2)), R2 = (SST - SSW) / SST)
}

# pseudo-F for every split between consecutive dates; d_idx = date rank of each sample
split_f <- function(D2, d_idx, min_seg) {
  ks <- min_seg:(max(d_idx) - min_seg)
  purrr::map_dbl(ks, ~ pseudo_f(D2, d_idx <= .x)[["F"]])
}

# Core search used by all functions. n_perm = 0 returns the estimate only.
break_search <- function(D2, dates, n_perm, min_seg = NULL) {
  u <- sort(unique(dates))
  di <- match(dates, u)
  n <- length(u)
  ms <- min_seg %||% max(2, floor(0.15 * n))
  if (n < 2 * ms) stop("Too few dates (", n, ") for min_seg = ", ms, ".", call. = FALSE)
  ks <- ms:(n - ms)
  Fs <- split_f(D2, di, ms)
  k <- ks[which.max(Fs)]
  p <- if (n_perm > 0) {
    null_F <- purrr::map_dbl(seq_len(n_perm), ~ {
      q <- sample(n)                    # permute whole dates (all samples of a date move together)
      max(split_f(D2, q[di], ms))       # the null includes the search for the best split
    })
    perm_p(null_F, max(Fs))
  } else NA_real_
  out <- tibble::tibble(last_pre = u[k], first_post = u[k + 1], F = max(Fs),
                        R2 = pseudo_f(D2, di <= k)[["R2"]], p = p, n_dates = n, min_seg = ms)
  attr(out, "profile") <- tibble::tibble(last_pre = u[ks], first_post = u[ks + 1], F = Fs)
  out
}

#' Find the date of an abrupt shift and test it
#'
#' Searches every split of the record between two consecutive sampling dates
#' (with at least `min_seg` dates on each side), computes the two-group
#' pseudo-F for each, and takes the maximum as the break. Its significance is
#' tested by permuting whole sampling dates and repeating the full search in
#' each permutation, so that the p-value accounts for having chosen the best
#' of many splits (the logic of Andrews 1993 for an unknown change point).
#'
#' Permuting dates assumes that they are exchangeable under the null, which
#' temporal autocorrelation partly violates. Check specificity on stretches
#' without a shift (see the vignette).
#'
#' @param d A `dist` object from [trait_distance()] or [taxa_distance()].
#' @param samples Tibble with `sample`, `date` (class Date) and `unit`.
#' @param n_perm Number of date permutations.
#' @param min_seg Minimum number of dates on each side. `NULL` uses 15% of the
#'   dates (at least 2).
#'
#' @return One-row tibble: `last_pre` and `first_post` (the dates on each side
#'   of the break), `F`, `R2`, `p`, `n_dates` and `min_seg`. The attribute
#'   `profile` holds the pseudo-F of every split.
#' @references Andrews DWK (1993) Tests for parameter instability and
#'   structural change with unknown change point. Econometrica 61: 821-856.
#' @export
#' @examples
#' w <- community_weights(shift_example$comm)
#' d <- trait_distance(cwm(w, shift_example$traits))
#' detect_shift(d, shift_example$samples, n_perm = 99)
detect_shift <- function(d, samples, n_perm = 999, min_seg = 3) {
  s <- align_samples(d, samples)
  break_search(squared(d), s$date, n_perm, min_seg)
}

#' Is the shift a step beyond a time trend?
#'
#' Fits a PERMANOVA (vegan::adonis2) with sampling unit, a time trend and a
#' step at the break, and tests the step by its marginal contribution, with
#' permutations restricted within sampling units. With `trend = "linear"`
#' the step must explain variation beyond a straight-line trend. With
#' `trend = "spline"` it must explain variation beyond a natural cubic
#' spline with `df` degrees of freedom, which also absorbs curved gradual
#' change. A gradual change need not be linear in the space of distances,
#' so the spline version is the stricter test of abruptness.
#'
#' @inheritParams detect_shift
#' @param break_after Last date before the break (for example `last_pre` from
#'   [detect_shift()]).
#' @param trend `"linear"` or `"spline"`.
#' @param df Degrees of freedom of the spline.
#' @return One-row tibble with the trend used, `R2_step`, `F_step` and `p_step`.
#' @export
step_vs_trend <- function(d, samples, break_after, trend = c("linear", "spline"),
                          df = 3, n_perm = 999) {
  trend <- match.arg(trend)
  s <- align_samples(d, samples) %>%
    dplyr::mutate(years = as.numeric(.data$date - min(.data$date)) / 365,
                  step = factor(.data$date > break_after),
                  unit = droplevels(factor(.data$unit)))
  multi_unit <- dplyr::n_distinct(s$unit) > 1
  rhs <- c(if (multi_unit) "unit",
           if (trend == "linear") "years" else paste0("splines::ns(years, df = ", df, ")"),
           "step")
  f <- stats::as.formula(paste("d ~", paste(rhs, collapse = " + ")))
  ctrl <- if (multi_unit) permute::how(blocks = s$unit, nperm = n_perm) else permute::how(nperm = n_perm)
  fit <- vegan::adonis2(f, data = s, by = "margin", permutations = ctrl)
  tibble::tibble(trend = if (trend == "linear") "linear" else paste0("spline (df = ", df, ")"),
                 R2_step = fit["step", "R2"], F_step = fit["step", "F"], p_step = fit["step", "Pr(>F)"])
}

#' Do traits carry information beyond taxonomy?
#'
#' Trait randomization null model: whole trait profiles are permuted among
#' taxa, which keeps the community data and the correlations among traits but
#' breaks the link between each taxon and its traits (the species-level
#' permutation of the fourth-corner family; Dray and Legendre 2008;
#' Peres-Neto et al. 2017). The statistic is the R2 of the split at
#' `break_after` in trait space. If the observed R2 exceeds the null, the
#' shift is more coherent in trait space than expected from taxonomic
#' turnover alone.
#'
#' @param weights Output of [community_weights()].
#' @param traits Trait table as in [cwm()].
#' @inheritParams step_vs_trend
#' @param binary Names of binary traits, as in [cwm()].
#' @return List with `summary` (one-row tibble with the observed R2, the null
#'   mean and 95th percentile, the p-value and the standardized effect size)
#'   and `null` (the null R2 values).
#' @references Dray S, Legendre P (2008) Testing the species traits-environment
#'   relationships: the fourth-corner problem revisited. Ecology 89: 3400-3412.
#'   Peres-Neto PR, Dray S, ter Braak CJF (2017) Linking trait variation to the
#'   environment: critical issues and improved solutions. Ecography 40: 806-816.
#' @export
trait_null <- function(weights, traits, samples, break_after, n_perm = 999, binary = NULL) {
  stat <- function(tr) {
    d <- trait_distance(cwm(weights, tr, binary))
    s <- align_samples(d, samples)
    pseudo_f(squared(d), s$date > break_after)[["R2"]]
  }
  obs <- stat(traits)
  null <- purrr::map_dbl(seq_len(n_perm), ~ {
    idx <- sample(nrow(traits))
    stat(dplyr::mutate(traits, dplyr::across(-"taxon", ~ .x[idx])))
  })
  list(summary = tibble::tibble(R2_obs = obs, R2_null_mean = mean(null),
                                R2_null_q95 = unname(stats::quantile(null, 0.95)),
                                p = perm_p(null, obs), SES = (obs - mean(null)) / stats::sd(null)),
       null = null)
}
