#' Example community record with a known shift
#'
#' Output of `simulate_community(seed = 2026)`: 27 irregular dates over three
#' years, five locations, 20 taxa, and an abrupt shift after the 12th date that
#' is linked to cell size (so trait descriptors detect it more easily than
#' taxonomic ones by construction). Not real data; see
#' `data-raw/shift_example.R`.
#'
#' @format A list with `comm` (sample, taxon, abundance), `samples` (sample,
#'   date, unit, location), `traits` (taxon and five traits), `sizes` (taxon,
#'   size) and `truth` (true last date before the shift).
"shift_example"
