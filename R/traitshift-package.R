#' traitshift: detect abrupt shifts in community composition and traits
#'
#' The workflow has five steps, each with its own function:
#'
#' 1. Describe each sample: [community_weights()], then [cwm()] with
#'    [trait_distance()] for traits, or [taxa_distance()] for composition.
#' 2. Find the break: [detect_shift()].
#' 3. Test whether it is a step and not a drift: [step_vs_trend()].
#' 4. Test whether traits add information beyond taxonomy: [trait_null()].
#' 5. Check robustness: [sampling_power()], [break_uncertainty()] and
#'    known-truth tests with [plant_shift()].
#'
#' Input data are long tibbles: `comm` (sample, taxon, abundance),
#' `samples` (sample, date, unit, and optionally location) and `traits`
#' (taxon plus one column per trait). See `vignette("traitshift")`.
#'
#' @keywords internal
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate transmute select filter arrange desc group_by ungroup summarise
#'   left_join count n n_distinct first if_else coalesce row_number across all_of
#' @importFrom tidyr pivot_longer pivot_wider complete expand_grid uncount unnest
#' @importFrom purrr map map_dbl map_lgl map2 map2_dbl imap list_rbind
#' @importFrom tibble tibble tribble
#' @importFrom splines ns
"_PACKAGE"

# Column names used inside dplyr and tidyr verbs. Declaring them here tells R CMD check that
# they are columns, not undefined global variables, so the code can use plain names
# (`mutate(w = abundance / sum(abundance))`) instead of `.data$abundance`.
utils::globalVariables(c(
  "abundance", "alpha_s", "cum", "date", "date_i", "date_index", "descriptor", "detected", "dropped",
  "expected_last_pre", "first_post", "flagella", "frac_dates", "full_last_pre", "group",
  "growth_rate", "h", "last_pre", "loc", "location", "log_volume", "n_loc", "p", "prop", "q",
  "q_target", "rel", "reps", "result", "same_break", "sample", "scenario", "significant", "silica",
  "size", "step", "surface_volume", "taxon", "trait", "unit", "value", "w", "years"
))
