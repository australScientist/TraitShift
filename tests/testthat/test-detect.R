ex <- shift_example
w  <- community_weights(ex$comm)
d  <- trait_distance(cwm(w, ex$traits))

test_that("pseudo_f matches vegan::adonis2", {
  g <- factor(ex$samples$date > ex$truth)
  pf <- pseudo_f(as.matrix(d)^2, g)
  ad <- vegan::adonis2(d ~ g, permutations = 0)
  expect_equal(unname(pf[["F"]]), ad$F[1], tolerance = 1e-8)
  expect_equal(unname(pf[["R2"]]), ad$R2[1], tolerance = 1e-8)
})

test_that("detect_shift finds the known break in the example", {
  set.seed(1)
  b <- detect_shift(d, ex$samples, n_perm = 99)
  expect_equal(b$last_pre, ex$truth)
  expect_lt(b$p, 0.05)
  expect_s3_class(attr(b, "profile"), "tbl_df")
})

test_that("a step beyond trend is found at the known break", {
  set.seed(1)
  s <- step_vs_trend(d, ex$samples, ex$truth, "spline", n_perm = 99)
  expect_lt(s$p_step, 0.05)
})

test_that("samples are aligned by label, not by row order", {
  b1 <- detect_shift(d, ex$samples, n_perm = 0)
  b2 <- detect_shift(d, ex$samples[rev(seq_len(nrow(ex$samples))), ], n_perm = 0)
  expect_equal(b1$last_pre, b2$last_pre)
})
