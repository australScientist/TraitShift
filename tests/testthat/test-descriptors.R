toy <- tibble::tibble(sample = rep(c("a", "b"), each = 2), taxon = rep(c("x", "y"), 2),
                      abundance = c(1, 3, 2, 2))

test_that("Hellinger weights are square roots of relative abundance", {
  w <- community_weights(toy)
  expect_equal(w$w, sqrt(c(0.25, 0.75, 0.5, 0.5)))
  expect_equal(attr(w, "transform"), "hellinger")
})

test_that("biomass weights multiply by size", {
  w <- community_weights(toy, by = "biomass", transform = "relative",
                         sizes = tibble::tibble(taxon = c("x", "y"), size = c(3, 1)))
  expect_equal(w$w[w$sample == "a"], c(0.5, 0.5))
  expect_error(community_weights(toy, by = "biomass"), "sizes")
})

test_that("CWM is the weighted mean, and binary traits give proportions", {
  tr <- tibble::tibble(taxon = c("x", "y"), size = c(10, 20), flag = c(1, 0))
  m <- cwm(community_weights(toy, transform = "relative"), tr)
  expect_equal(m$size, c(0.25 * 10 + 0.75 * 20, 15))
  expect_equal(m$flag, c(0.25, 0.5))
  expect_equal(attr(m, "continuous"), "size")
})

test_that("distances carry sample labels", {
  d <- taxa_distance(community_weights(toy))
  expect_equal(attr(d, "Labels"), c("a", "b"))
})
