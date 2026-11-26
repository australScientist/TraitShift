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
  with_local_seed(seed, {

    # Taxa and their traits ----------------------------------------------------------------------
    taxa   <- sprintf("Taxon%02d", seq_len(n_taxa))
    traits <- tibble(
      taxon       = taxa,
      log_volume  = stats::rnorm(n_taxa, 2.5, 0.8),
      growth_rate = stats::rnorm(n_taxa, 0, 1),
      flagella    = stats::rbinom(n_taxa, 1, 0.4),
      silica      = stats::rbinom(n_taxa, 1, 0.3)) %>%
      mutate(surface_volume = 6 * 10^(-log_volume / 3))   # sphere-like: S/V falls with size
    sizes <- traits %>%
      transmute(taxon, size = 10^log_volume)

    # Irregular sampling dates over three years --------------------------------------------------
    start  <- as.Date("2016-12-01")
    dates  <- sort(start + sort(sample(0:(3 * 365), n_dates)))
    t_year <- as.numeric(dates - start) / 365

    # Log-abundance of each taxon: base level, shift, seasonality and noise -----------------------
    base_level <- stats::rnorm(n_taxa, 0, 1.5)
    # after the break, larger taxa gain (shift linked to cell size) plus some taxon noise
    shift      <- shift_size * as.vector(scale(traits$log_volume)) + stats::rnorm(n_taxa, 0, 0.3)
    amplitude  <- stats::rnorm(n_taxa, 0, 0.7)            # strength of the seasonal cycle
    phase      <- stats::runif(n_taxa, 0, 2 * pi)         # timing of the seasonal peak

    # AR(1) noise, shared by all locations: each date resembles the previous one
    ar_noise <- matrix(0, n_dates, n_taxa)
    ar_noise[1, ] <- stats::rnorm(n_taxa, 0, 0.5)
    for (j in 2:n_dates) {
      ar_noise[j, ] <- 0.6 * ar_noise[j - 1, ] + stats::rnorm(n_taxa, 0, 0.4)
    }

    # One sample per date and location; each location has its own fixed offsets
    grid <- expand_grid(date_i = seq_len(n_dates), loc = seq_len(n_locations))
    location_effect <- matrix(stats::rnorm(n_locations * n_taxa, 0, 0.3), n_locations, n_taxa)

    # Counts: multinomial draw of `count` individuals from the expected composition
    draw_counts <- function(r) {
      j <- grid$date_i[r]
      l <- grid$loc[r]
      log_abundance <- base_level +
        (j > break_after) * shift +
        amplitude * sin(2 * pi * t_year[j] + phase) +
        ar_noise[j, ] +
        location_effect[l, ]
      expected_props <- exp(log_abundance) / sum(exp(log_abundance))
      as.vector(stats::rmultinom(1, count, expected_props))
    }
    counts <- map(seq_len(nrow(grid)), draw_counts)

    # Output tables ------------------------------------------------------------------------------
    samples <- grid %>%
      transmute(sample   = sprintf("S%03d", row_number()),
                date     = dates[date_i],
                unit     = paste0("L", loc),
                location = unit)
    comm <- samples %>%
      select(sample) %>%
      mutate(taxon = list(taxa), abundance = counts) %>%
      unnest(c(taxon, abundance))

    list(comm    = comm,
         samples = samples,
         traits  = select(traits, taxon, log_volume, surface_volume, growth_rate, flagella, silica),
         sizes   = sizes,
         truth   = dates[break_after])
  })
}

# Evaluate `code` with a fixed seed and restore the caller's random-number state afterwards,
# so that simulating data does not change the random numbers of the rest of a session.
with_local_seed <- function(seed, code) {
  old_seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (!is.null(old_seed)) assign(".Random.seed", old_seed, globalenv()))
  set.seed(seed)
  code
}
