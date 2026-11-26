ex <- shift_example

test_that("alpha = 0 leaves relative composition unchanged", {
  p0 <- plant_shift(ex$comm, ex$samples, ex$comm[1:5, c("taxon", "abundance")], alpha = 0,
                    shape = "ramp")
  rel <- function(x) x %>% dplyr::group_by(.data$sample) %>%
    dplyr::mutate(r = .data$abundance / sum(.data$abundance)) %>% dplyr::ungroup() %>%
    dplyr::arrange(.data$sample, .data$taxon) %>% dplyr::pull(.data$r)
  expect_equal(rel(p0), rel(ex$comm))
})

test_that("alpha = 1 after the step reproduces the target", {
  tgt <- tibble::tibble(taxon = "Taxon01", abundance = 1)
  p1 <- plant_shift(ex$comm, ex$samples, tgt, alpha = 1, after = ex$truth)
  late <- ex$samples$sample[ex$samples$date > ex$truth]
  x <- p1 %>% dplyr::filter(.data$sample %in% late) %>% dplyr::group_by(.data$sample) %>%
    dplyr::summarise(share = .data$abundance[.data$taxon == "Taxon01"] / sum(.data$abundance))
  expect_true(all(abs(x$share - 1) < 1e-12))
})
