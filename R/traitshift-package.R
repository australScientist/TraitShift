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
#' @importFrom rlang .data :=
#' @importFrom splines ns
"_PACKAGE"
