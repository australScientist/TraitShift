ex <- shift_example

test_that("alpha = 0 leaves relative composition unchanged", {
  p0 <- plant_shift(ex$comm, ex$samples, ex$comm[1:5, c("taxon", "abundance")], alpha = 0,
                    shape = "ramp")
  # relative abundance of each taxon within its sample, in a fixed order
  relative <- function(x) {
    x %>%
      dplyr::group_by(sample) %>%
      dplyr::mutate(r = abundance / sum(abundance)) %>%
      dplyr::ungroup() %>%
      dplyr::arrange(sample, taxon) %>%
      dplyr::pull(r)
  }
  expect_equal(relative(p0), relative(ex$comm))
})

test_that("alpha = 1 after the step reproduces the target", {
  tgt <- tibble::tibble(taxon = "Taxon01", abundance = 1)
  p1 <- plant_shift(ex$comm, ex$samples, tgt, alpha = 1, after = ex$truth)
  late <- ex$samples$sample[ex$samples$date > ex$truth]
  # after the step, Taxon01 (the whole target) must be the whole community
  share_of_target <- p1 %>%
    dplyr::filter(sample %in% late) %>%
    dplyr::group_by(sample) %>%
    dplyr::summarise(share = abundance[taxon == "Taxon01"] / sum(abundance))
  expect_true(all(abs(share_of_target$share - 1) < 1e-12))
})
