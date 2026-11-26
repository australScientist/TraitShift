#' Default sampling-effort scenarios
#'
#' Fractions of dates kept and number of locations kept, as used in the
#' Los Molinos study. `NA` locations keeps all of them.
#'
#' @return Tibble with `scenario`, `frac_dates` and `n_loc`.
#' @export
default_scenarios <- function() {
  tibble::tribble(
    ~scenario,               ~frac_dates, ~n_loc,
    "all data",              1,           NA,
    "2/3 dates",             2 / 3,       NA,
    "1/2 dates",             1 / 2,       NA,
    "1/3 dates",             1 / 3,       NA,
    "3 locations",           1,           3,
    "1 location",            1,           1,
    "1 location, 1/2 dates", 1 / 2,       1)
}

#' How does detection depend on sampling effort?
#'
#' Thins the record (fewer dates, fewer locations, or both), repeats the full
#' change-point test in each replicate and counts a detection when the break
#' is significant and its interval overlaps a window defined a priori, for
#' example from a known disturbance. Defining the window independently of the
#' community data avoids judging the method by its own full-data result.
#' Locations are dropped whole (all units of a location together), because
#' units of the same location (for example, two depths) are not independent
#' replicates.
#'
#' The same thinned replicates are used for every descriptor, so their
#' detection rates can be compared directly.
#'
#' @param d A `dist` object or a named list of them (same samples).
#' @param samples Tibble with `sample`, `date`, `unit` and optionally
#'   `location`.
#' @param window Two dates: start and end of the a priori window.
#' @param scenarios Tibble as in [default_scenarios()].
#' @param n_reps Replicates per scenario (the "all data" scenario is run once).
#' @param n_perm Date permutations per replicate.
#' @param locations Locations eligible for spatial thinning (for example,
#'   those that span the whole record). `NULL` uses all.
#' @param dates_pool Dates eligible for temporal thinning. `NULL` uses all.
#' @return List with `summary` (detection rates and the share of significant
#'   breaks anywhere) and `replicates` (one row per replicate and descriptor).
#' @export
sampling_power <- function(d, samples, window, scenarios = default_scenarios(),
                           n_reps = 150, n_perm = 99, locations = NULL, dates_pool = NULL) {
  d <- as_dist_list(d)
  s <- align_samples(d[[1]], samples)
  D2 <- purrr::map(d, squared)
  locations <- locations %||% unique(s$location)
  dates_pool <- dates_pool %||% sort(unique(s$date))
  window <- as.Date(window)

  one_rep <- function(frac_dates, n_loc) {
    keep_dates <- sample(dates_pool, round(frac_dates * length(dates_pool)))
    keep_loc <- if (is.na(n_loc)) unique(s$location) else sample(locations, n_loc)
    i <- which(s$date %in% keep_dates & s$location %in% keep_loc)
    if (dplyr::n_distinct(s$date[i]) < 4) return(NULL)
    purrr::imap_dfr(D2, ~ break_search(.x[i, i], s$date[i], n_perm) %>%
                      dplyr::mutate(descriptor = .y))
  }

  reps <- scenarios %>%
    dplyr::mutate(reps = dplyr::if_else(.data$scenario == "all data", 1, n_reps)) %>%
    tidyr::uncount(.data$reps, .id = "rep") %>%
    dplyr::mutate(res = purrr::map2(.data$frac_dates, .data$n_loc, one_rep)) %>%
    tidyr::unnest("res")

  summary <- reps %>%
    dplyr::mutate(sig = .data$p < 0.05,
                  hit = .data$sig & .data$first_post > window[1] & .data$last_pre < window[2]) %>%
    dplyr::group_by(.data$scenario, .data$descriptor) %>%
    dplyr::summarise(n_reps = dplyr::n(), detection = mean(.data$hit),
                     any_significant = mean(.data$sig), .groups = "drop") %>%
    dplyr::mutate(scenario = factor(.data$scenario, levels = scenarios$scenario)) %>%
    dplyr::arrange(.data$scenario, .data$descriptor)
  list(summary = summary, replicates = reps)
}

#' How certain is the date of the break?
#'
#' Two complementary views. A bootstrap of whole locations (with replacement;
#' Efron and Tibshirani 1993) repeats the search for the break in each
#' resample and reports the most frequent break and the set of most frequent
#' breaks that together cover 95% of resamples. A date jackknife drops one
#' date at a time and reports whether the break separates the same remaining
#' dates.
#'
#' @inheritParams sampling_power
#' @param n_boot Bootstrap resamples.
#' @param min_seg Minimum dates on each side, as in [detect_shift()].
#' @return List with `bootstrap` (summary per descriptor), `bootstrap_freq`
#'   (frequency of every break) and `jackknife` (summary per descriptor).
#' @references Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap.
#'   Chapman & Hall.
#' @export
break_uncertainty <- function(d, samples, n_boot = 999, locations = NULL, min_seg = 3) {
  d <- as_dist_list(d)
  s <- align_samples(d[[1]], samples)
  D2 <- purrr::map(d, squared)
  locations <- locations %||% unique(s$location)
  lt <- which(s$location %in% locations)

  boot <- purrr::map_dfr(seq_len(n_boot), function(b) {
    locs <- sample(locations, replace = TRUE)
    i <- unlist(purrr::map(locs, ~ which(s$location == .x)))
    purrr::imap_dfr(D2, ~ break_search(.x[i, i], s$date[i], 0, min_seg) %>%
                      dplyr::mutate(descriptor = .y))
  })
  freq <- boot %>%
    dplyr::count(.data$descriptor, .data$last_pre, .data$first_post) %>%
    dplyr::group_by(.data$descriptor) %>%
    dplyr::mutate(prop = .data$n / sum(.data$n)) %>%
    dplyr::arrange(.data$descriptor, dplyr::desc(.data$prop)) %>%
    dplyr::mutate(cum = cumsum(.data$prop)) %>%
    dplyr::ungroup()
  boot_summary <- freq %>%
    dplyr::group_by(.data$descriptor) %>%
    dplyr::summarise(modal_last_pre = dplyr::first(.data$last_pre),
                     modal_first_post = dplyr::first(.data$first_post),
                     prop_modal = dplyr::first(.data$prop),
                     set95_from = min(.data$last_pre[seq_len(which(.data$cum >= 0.95)[1])]),
                     set95_to = max(.data$first_post[seq_len(which(.data$cum >= 0.95)[1])]),
                     .groups = "drop")

  dates <- sort(unique(s$date[lt]))
  full <- purrr::imap_dfr(D2, ~ break_search(.x[lt, lt], s$date[lt], 0, min_seg) %>%
                            dplyr::mutate(descriptor = .y)) %>%
    dplyr::select("descriptor", full_last_pre = "last_pre")
  jack <- purrr::map_dfr(dates, function(dd) {
    i <- lt[s$date[lt] != dd]
    purrr::imap_dfr(D2, ~ break_search(.x[i, i], s$date[i], 0, min_seg) %>%
                      dplyr::mutate(descriptor = .y)) %>%
      dplyr::mutate(dropped = dd)
  }) %>%
    dplyr::left_join(full, by = "descriptor") %>%
    dplyr::mutate(expected = as.Date(purrr::map2_dbl(.data$dropped, .data$full_last_pre,
                                                      ~ max(dates[dates != .x & dates <= .y]))),
                  same_break = .data$last_pre == .data$expected)
  jack_summary <- jack %>%
    dplyr::group_by(.data$descriptor) %>%
    dplyr::summarise(n_dropped = dplyr::n(), n_same = sum(.data$same_break),
                     dropped_when_moved = paste(format(.data$dropped[!.data$same_break]), collapse = "; "),
                     .groups = "drop")
  list(bootstrap = boot_summary, bootstrap_freq = freq, jackknife = jack_summary)
}
