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
  # This function runs thousands of times inside the permutation tests, so it works on the
  # matrix directly instead of on tables.
  #
  # In PERMANOVA, a sum of squares can be computed without coordinates: the sum of squares of
  # a group of samples equals the sum of all squared distances among them divided by twice
  # their number (Anderson 2001, eq. 1-2). `sum(D2)` counts every pair twice (i-j and j-i),
  # which is why we divide by 2 * n.
  in_first <- group == group[1]                 # TRUE for the samples of the first group
  n_total  <- length(group)

  ss_total  <- sum(D2) / (2 * n_total)
  ss_within <- sum(D2[in_first, in_first])   / (2 * sum(in_first)) +
               sum(D2[!in_first, !in_first]) / (2 * sum(!in_first))
  ss_between <- ss_total - ss_within

  # Two groups: 1 degree of freedom between groups, n - 2 within
  c(F  = ss_between / (ss_within / (n_total - 2)),
    R2 = ss_between / ss_total)
}

# Pseudo-F of every candidate split of the record.
# `date_rank` is the rank of the date of each sample (1 = first date). A split "after date k"
# puts the samples of dates 1..k before the break and the rest after it. Splits leave at least
# `min_seg` dates on each side.
split_f <- function(D2, date_rank, min_seg) {
  candidate_k <- min_seg:(max(date_rank) - min_seg)
  map_dbl(candidate_k, \(k) pseudo_f(D2, date_rank <= k)[["F"]])
}

# Core of the method, used by all the functions that search for a break.
#
# 1. Score every split between consecutive dates with the pseudo-F and take the largest as
#    the break.
# 2. Test it: permute whole dates (all the samples of a date move together to a new position
#    in time) and, in each permutation, repeat the full search and keep its maximum. Repeating
#    the search matters: some split always has a high F by chance, so the null distribution
#    must include the step of choosing the best split (Andrews 1993).
#
# `n_perm = 0` skips the test and returns only the estimate (used by the bootstrap).
break_search <- function(D2, dates, n_perm, min_seg = NULL) {
  unique_dates <- sort(unique(dates))
  date_rank    <- match(dates, unique_dates)
  n_dates      <- length(unique_dates)

  # By default, at least 15% of the dates on each side (and never fewer than 2)
  min_seg <- min_seg %||% max(2, floor(0.15 * n_dates))
  if (n_dates < 2 * min_seg) {
    stop("Too few dates (", n_dates, ") for min_seg = ", min_seg, ".", call. = FALSE)
  }

  # Step 1: observed profile of pseudo-F and the best split
  candidate_k <- min_seg:(n_dates - min_seg)
  observed_F  <- split_f(D2, date_rank, min_seg)
  best_k      <- candidate_k[which.max(observed_F)]

  # Step 2: permutation null of the maximum pseudo-F
  p_value <- NA_real_
  if (n_perm > 0) {
    max_F_after_permuting_dates <- function(i) {
      new_rank_of_each_date <- sample(n_dates)
      max(split_f(D2, new_rank_of_each_date[date_rank], min_seg))
    }
    null_max_F <- map_dbl(seq_len(n_perm), max_F_after_permuting_dates)
    p_value    <- perm_p(null_max_F, max(observed_F))
  }

  result <- tibble(
    last_pre   = unique_dates[best_k],            # last date before the break
    first_post = unique_dates[best_k + 1],        # first date after it
    F          = max(observed_F),
    R2         = pseudo_f(D2, date_rank <= best_k)[["R2"]],
    p          = p_value,
    n_dates    = n_dates,
    min_seg    = min_seg
  )
  # The pseudo-F of every split, for plotting the profile
  attr(result, "profile") <- tibble(
    last_pre   = unique_dates[candidate_k],
    first_post = unique_dates[candidate_k + 1],
    F          = observed_F
  )
  result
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
  samples <- align_samples(d, samples)
  break_search(squared(d), samples$date, n_perm, min_seg)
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

  samples <- align_samples(d, samples) %>%
    mutate(years = as.numeric(date - min(date)) / 365,   # time since the first sample
           step  = factor(date > break_after),           # FALSE before the break, TRUE after
           unit  = droplevels(factor(unit)))
  several_units <- n_distinct(samples$unit) > 1

  # Model: d ~ unit + trend + step. The step is tested by its marginal contribution, that is,
  # after unit and trend have taken all the variation they can explain.
  trend_term <- if (trend == "linear") "years" else paste0("splines::ns(years, df = ", df, ")")
  terms      <- c(if (several_units) "unit", trend_term, "step")
  model      <- stats::as.formula(paste("d ~", paste(terms, collapse = " + ")))

  # With several units, samples are permuted only within their own unit, so that differences
  # between units do not leak into the test of the step
  permutation_design <- if (several_units) {
    permute::how(blocks = samples$unit, nperm = n_perm)
  } else {
    permute::how(nperm = n_perm)
  }
  fit <- vegan::adonis2(model, data = samples, by = "margin", permutations = permutation_design)

  tibble(
    trend   = if (trend == "linear") "linear" else paste0("spline (df = ", df, ")"),
    R2_step = fit["step", "R2"],
    F_step  = fit["step", "F"],
    p_step  = fit["step", "Pr(>F)"]
  )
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

  # R2 of the split at the break in trait space, for a given trait table
  R2_at_break <- function(trait_table) {
    d       <- trait_distance(cwm(weights, trait_table, binary))
    aligned <- align_samples(d, samples)
    pseudo_f(squared(d), aligned$date > break_after)[["R2"]]
  }

  # One null replicate: the trait profiles (whole rows) are shuffled among taxa
  R2_with_shuffled_traits <- function(i) {
    new_order <- sample(nrow(traits))
    shuffled  <- traits %>%
      mutate(across(-taxon, ~ .x[new_order]))
    R2_at_break(shuffled)
  }

  observed <- R2_at_break(traits)
  null_R2  <- map_dbl(seq_len(n_perm), R2_with_shuffled_traits)

  summary <- tibble(
    R2_obs       = observed,
    R2_null_mean = mean(null_R2),
    R2_null_q95  = unname(stats::quantile(null_R2, 0.95)),
    p            = perm_p(null_R2, observed),
    SES          = (observed - mean(null_R2)) / stats::sd(null_R2)   # standardized effect size
  )
  list(summary = summary, null = null_R2)
}
