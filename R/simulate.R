#' Simulate a community record with a known abrupt shift
#'
#' Generates a short, irregular monitoring record with several sampling
#' locations, seasonality, temporally autocorrelated noise and an abrupt
#' shift in composition after a known date. The shift is linked to traits:
#' taxa with larger cells gain after the break, so trait-based descriptors
#' carry information beyond taxonomy. Counts are multinomial draws, as in a
#' microscope count of a fixed number of individuals.
#'
#' This is a teaching and testing dataset, not a model of any real system.
#' Because the simulated shift is linked to a trait, trait-based descriptors
#' detect it more easily than taxonomic ones by construction; the example
#' illustrates the workflow, it does not demonstrate that traits are better.
#'
#' @param n_taxa Number of taxa.
#' @param n_dates Number of sampling dates (irregularly spaced over three years).
#' @param n_locations Number of sampling locations (one unit each).
#' @param break_after Index of the last date before the shift.
#' @param shift_size Strength of the shift (in log-odds per standard deviation of the size trait).
#' @param count Individuals counted per sample.
#' @param seed Random seed.
#' @return List with `comm`, `samples`, `traits`, `sizes` and `truth` (the
#'   true last date before the shift).
#' @export
#' @examples
#' sim <- simulate_community(seed = 1)
#' sim$truth
simulate_community <- function(n_taxa = 20, n_dates = 27, n_locations = 5, break_after = 12,
                               shift_size = 0.4, count = 400, seed = 1) {
  withr_seed <- function(code) { old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
    set.seed(seed); on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv())); code }
  withr_seed({
    taxa <- sprintf("Taxon%02d", seq_len(n_taxa))
    traits <- tibble::tibble(
      taxon = taxa,
      log_volume = stats::rnorm(n_taxa, 2.5, 0.8),
      growth_rate = stats::rnorm(n_taxa, 0, 1),
      flagella = stats::rbinom(n_taxa, 1, 0.4),
      silica = stats::rbinom(n_taxa, 1, 0.3)) %>%
      dplyr::mutate(surface_volume = 6 * 10^(-.data$log_volume / 3))   # sphere-like scaling
    sizes <- dplyr::transmute(traits, .data$taxon, size = 10^.data$log_volume)

    start <- as.Date("2016-12-01")
    dates <- sort(start + sort(sample(0:(3 * 365), n_dates)))
    t_year <- as.numeric(dates - start) / 365

    base <- stats::rnorm(n_taxa, 0, 1.5)
    shift <- shift_size * as.vector(scale(traits$log_volume)) + stats::rnorm(n_taxa, 0, 0.3)
    amp <- stats::rnorm(n_taxa, 0, 0.7)
    phase <- stats::runif(n_taxa, 0, 2 * pi)
    ar <- matrix(0, n_dates, n_taxa)                 # AR(1) noise shared by all locations
    ar[1, ] <- stats::rnorm(n_taxa, 0, 0.5)
    for (j in 2:n_dates) ar[j, ] <- 0.6 * ar[j - 1, ] + stats::rnorm(n_taxa, 0, 0.4)

    grid <- tidyr::expand_grid(date_i = seq_len(n_dates), loc = seq_len(n_locations))
    loc_eff <- matrix(stats::rnorm(n_locations * n_taxa, 0, 0.3), n_locations, n_taxa)
    counts <- purrr::map(seq_len(nrow(grid)), function(r) {
      j <- grid$date_i[r]; l <- grid$loc[r]
      eta <- base + (j > break_after) * shift + amp * sin(2 * pi * t_year[j] + phase) + ar[j, ] + loc_eff[l, ]
      as.vector(stats::rmultinom(1, count, exp(eta) / sum(exp(eta))))
    })
    samples <- grid %>%
      dplyr::transmute(sample = sprintf("S%03d", dplyr::row_number()),
                       date = dates[.data$date_i],
                       unit = paste0("L", .data$loc), location = .data$unit)
    comm <- samples %>%
      dplyr::select("sample") %>%
      dplyr::mutate(taxon = list(taxa), abundance = counts) %>%
      tidyr::unnest(c("taxon", "abundance"))
    list(comm = comm, samples = samples,
         traits = dplyr::select(traits, "taxon", "log_volume", "surface_volume", "growth_rate",
                                "flagella", "silica"),
         sizes = sizes, truth = dates[break_after])
  })
}
