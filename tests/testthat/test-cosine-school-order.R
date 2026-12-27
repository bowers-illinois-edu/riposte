test_that("a standalone cosine score ranks the exact school means", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  # With just one block riposte recommends adding the score directly
  # to representations. Cosine decreases with rank. Only the treated
  # school has rank 4 because (1 + 1e-16)/2 exceeds 0.5. If the
  # second pupil has outcome zero instead, both schools share rank 3.5.
  d <- data.frame(y = c(1, 1e-16, 0.5, 0, 0.1), z = c(1, 1, 0, 0, 0))
  for (ids in list(c(1, 1, 2, 3, 4), c(2, 2, 1, 3, 4))) {
    for (second in c(1e-16, 0)) {
      d$y[2] <- second
      fit <- riposte_test(y ~ z, d, clusters = ids, engine = "enumerate",
                          representations = list(cosine = riposte_cosine),
                          alternative = "less",
                          minp = riposte_minp_control(pvalue = "randomization"))
      expected <- if (second == 0) { 2 / 4 } else { 1 / 4 }
      expect_equal(fit$component_p[["cosine"]], expected, tolerance = 1e-14)
      expect_equal(fit$p.value, expected, tolerance = 0)
    }
  }
})
