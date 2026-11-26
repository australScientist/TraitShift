# traitshift

Detect and test abrupt shifts in short, irregular community monitoring
records, using taxonomic composition and community-weighted mean traits.

> **Status: experimental (0.1.0).** Developed and validated on one
> three-year phytoplankton record with one disturbance. Read "Scope" before
> using it on other systems.

## Install

```r
# install.packages("remotes")
remotes::install_github("YOUR-GITHUB-USER/traitshift", build_vignettes = TRUE)
```

## What it does

| Step | Function |
|---|---|
| Weights by abundance or biomass (Hellinger or relative) | `community_weights()` |
| Community-weighted mean traits; Gower and Hellinger distances | `cwm()`, `trait_distance()`, `taxa_distance()` |
| Change point with a date-permutation null that includes the search | `detect_shift()` |
| Step beyond a linear or flexible (spline) time trend | `step_vs_trend()` |
| Trait randomization null model: do traits add beyond taxonomy? | `trait_null()` |
| Detection under reduced sampling, with an a priori window | `sampling_power()` |
| Uncertainty of the break date (location bootstrap, date jackknife) | `break_uncertainty()` |
| Known-truth tests: plant a shift into a real series | `plant_shift()` |
| Simulated example data | `simulate_community()`, `shift_example` |

Input is three long tibbles: `comm` (sample, taxon, abundance), `samples`
(sample, date, unit, location) and `traits` (taxon plus trait columns). Any
group of organisms with abundances and traits works.

```r
library(traitshift)
w <- community_weights(shift_example$comm)
d <- trait_distance(cwm(w, shift_example$traits))
detect_shift(d, shift_example$samples, n_perm = 999)
```

See `vignette("traitshift")` for the full workflow.

## Scope

- Tested on one record (27 dates over three years, 9 sampling units, one
  hydrological disturbance). Generality to other systems has not been
  shown yet.
- Date permutations assume dates are exchangeable under the null. Temporal
  autocorrelation partly violates this; check false alarms on stretches
  without a shift.
- In the test record, only abundance-weighted traits separated planted steps
  from planted gradual drifts cleanly. Biomass weighting was more sensitive
  but also responded to succession within a state. Use both.
- Sizes (cell volumes) from trait databases were adequate in the test record
  (results unchanged with random errors up to a factor of two), but check
  this in your own data.

## Citation

Marconi G et al. (in preparation). Please cite the paper and the version of
the package you used (Zenodo DOI of the release).

## License

MIT.
