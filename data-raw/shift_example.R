# Builds the example dataset shipped with the package
devtools::load_all()
shift_example <- simulate_community(seed = 2026)
usethis::use_data(shift_example, overwrite = TRUE)
