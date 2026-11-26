#' Default sampling-effort scenarios
#'
#' Fractions of dates kept and number of locations kept, as used in the
#' Los Molinos study. `NA` locations keeps all of them.
#'
#' @return Tibble with `scenario`, `frac_dates` and `n_loc`.
#' @export
default_scenarios <- function() {
  tribble(
    ~scenario,               ~frac_dates, ~n_loc,
    "all data",              1,           NA,
    "2/3 dates",             2 / 3,       NA,
    "1/2 dates",             1 / 2,       NA,
    "1/3 dates",             1 / 3,       NA,
    "3 locations",           1,           3,
    "1 location",            1,           1,
    "1 location, 1/2 dates", 1 / 2,       1)
}

# Run the break search on the samples `rows` for every descriptor, and stack the results
# (one row per descriptor). Used by the thinning and the bootstrap.
search_all_descriptors <- function(D2_list, dates, rows, n_perm, min_seg = NULL) {
  D2_list %>%
    imap(\(D2, name) break_search(D2[rows, rows], dates[rows], n_perm, min_seg) %>%
           mutate(descriptor = name)) %>%
    list_rbind()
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
  d       <- as_dist_list(d)
  samples <- align_samples(d[[1]], samples)
  D2_list <- map(d, squared)

  locations  <- locations %||% unique(samples$location)
  dates_pool <- dates_pool %||% sort(unique(samples$date))
  window     <- as.Date(window)

  # One thinned replicate: draw the dates and the locations to keep, then search for the break
  # in every descriptor with the same samples
  one_replicate <- function(frac_dates, n_loc) {
    kept_dates     <- sample(dates_pool, round(frac_dates * length(dates_pool)))
    kept_locations <- if (is.na(n_loc)) unique(samples$location) else sample(locations, n_loc)
    rows <- which(samples$date %in% kept_dates & samples$location %in% kept_locations)
    if (n_distinct(samples$date[rows]) < 4) {
      return(NULL)                                    # too few dates left to search
    }
    search_all_descriptors(D2_list, samples$date, rows, n_perm)
  }

  replicates <- scenarios %>%
    mutate(reps = if_else(scenario == "all data", 1, n_reps)) %>%   # full data: one run
    uncount(reps, .id = "rep", .remove = FALSE) %>%              # keep `reps`, as before
    mutate(result = map2(frac_dates, n_loc, one_replicate)) %>%
    unnest(result)

  # A detection is a significant break whose interval (last_pre, first_post) overlaps the window
  summary <- replicates %>%
    mutate(significant = p < 0.05,
           detected    = significant & first_post > window[1] & last_pre < window[2]) %>%
    group_by(scenario, descriptor) %>%
    summarise(n_reps          = n(),
              detection       = mean(detected),
              any_significant = mean(significant),
              .groups = "drop") %>%
    mutate(scenario = factor(scenario, levels = scenarios$scenario)) %>%
    arrange(scenario, descriptor)

  list(summary = summary, replicates = replicates)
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
  d       <- as_dist_list(d)
  samples <- align_samples(d[[1]], samples)
  D2_list <- map(d, squared)

  locations    <- locations %||% unique(samples$location)
  rows_in_locs <- which(samples$location %in% locations)

  # Bootstrap ------------------------------------------------------------------------------------
  # Each resample draws locations with replacement; a location drawn twice enters twice.
  one_bootstrap <- function(b) {
    drawn <- sample(locations, replace = TRUE)
    rows  <- unlist(map(drawn, \(loc) which(samples$location == loc)))
    search_all_descriptors(D2_list, samples$date, rows, n_perm = 0, min_seg = min_seg)
  }
  boot <- map(seq_len(n_boot), one_bootstrap) %>%
    list_rbind()

  # How often each break was chosen, from the most to the least frequent
  freq <- boot %>%
    count(descriptor, last_pre, first_post) %>%
    group_by(descriptor) %>%
    mutate(prop = n / sum(n)) %>%
    arrange(descriptor, desc(prop)) %>%
    mutate(cum = cumsum(prop)) %>%
    ungroup()

  # Most frequent break, and the range of dates spanned by the most frequent breaks that
  # together cover 95% of the resamples
  boot_summary <- freq %>%
    group_by(descriptor) %>%
    summarise(modal_last_pre   = first(last_pre),
              modal_first_post = first(first_post),
              prop_modal       = first(prop),
              set95_from       = min(last_pre[seq_len(which(cum >= 0.95)[1])]),
              set95_to         = max(first_post[seq_len(which(cum >= 0.95)[1])]),
              .groups = "drop")

  # Jackknife of dates -----------------------------------------------------------------------------
  # Drop one date at a time and check whether the break still separates the same dates. When the
  # dropped date is the last one before the break, the "same" break moves to the previous date.
  dates <- sort(unique(samples$date[rows_in_locs]))

  full_break <- search_all_descriptors(D2_list, samples$date, rows_in_locs,
                                       n_perm = 0, min_seg = min_seg) %>%
    select(descriptor, full_last_pre = last_pre)

  without_date <- function(dropped_date) {
    rows <- rows_in_locs[samples$date[rows_in_locs] != dropped_date]
    search_all_descriptors(D2_list, samples$date, rows, n_perm = 0, min_seg = min_seg) %>%
      mutate(dropped = dropped_date)
  }
  # the last remaining date on or before the full-data break, once `dropped` is removed
  expected_break <- function(dropped, full_last_pre) {
    max(dates[dates != dropped & dates <= full_last_pre])
  }

  jack <- map(dates, without_date) %>%
    list_rbind() %>%
    left_join(full_break, by = "descriptor") %>%
    mutate(expected_last_pre = as.Date(map2_dbl(dropped, full_last_pre, expected_break)),
           same_break        = last_pre == expected_last_pre)

  jack_summary <- jack %>%
    group_by(descriptor) %>%
    summarise(n_dropped          = n(),
              n_same             = sum(same_break),
              dropped_when_moved = paste(format(dropped[!same_break]), collapse = "; "),
              .groups = "drop")

  list(bootstrap = boot_summary, bootstrap_freq = freq, jackknife = jack_summary)
}
