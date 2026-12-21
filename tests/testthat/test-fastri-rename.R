# A single Cauchy component lets us check the tail directly. Among the
# 4 * 3 assignments, either 2 can be treated in the first block, but both
# 1s must be treated in the second block to reach the maximum.
test_that("one-sided Cauchy includes all ties at both endpoints", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.0")
  d <- data.frame(y = c(0, 1, 2, 2, 0, 1, 1), z = c(0, 0, 0, 1, 0, 1, 1),
                  b = c(1, 1, 1, 1, 2, 2, 2))
  for (side in c("greater", "less")) {
    if (side == "less") { d$y <- -d$y }
    fit <- riposte_test(y ~ z | b, d, representations = list(raw = identity),
                        statistic = "cauchy", alternative = side,
                        engine = "saddlepoint")
    expect_equal(fit$component_p, c(raw = 2 / 12))
    expect_equal(fit$p.value, 2 / 12)
    expect_identical(fit$alternative, side)
  }
})

test_that("the quadratic uses the paired design and the fastRI saddlepoint tail", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.0")
  # Six pairs have differences (1,-3) in y and y^2. The other six
  # have differences (1,3). Each contributes one quarter of the outer
  # product to the covariance. The off-diagonal terms therefore cancel.
  # Treating five high scores per group gives centred sums (4,0).
  d <- data.frame(y = c(rep(c(-2, -1), 6), rep(1:2, 6)),
                  z = rep(c(rep(0:1, 5), 1:0), 2), b = rep(1:12, each = 2))
  reps <- list(raw = identity, square = function(y) { y^2 })
  fit <- riposte_test(y ~ z | b, d, representations = reps,
                      statistic = "quadratic", engine = "saddlepoint")
  expect_equal(fit$statistic, 4^2 / 3)
  expect_equal(fit$df, 2)
  # Q exceeds its null mean of 2 so this exercises the saddlepoint.
  direct <- fastRI::fastperm_spa_quadratic(cbind(d$y, d$y^2), d$z, d$b,
                                           method = "saddlepoint")
  expect_equal(fit$p.value, direct$p.value, tolerance = 1e-7)
  expect_true(is.finite(fit$p.value) && fit$p.value > 0 && fit$p.value < 1)
  expect_output(print(fit), "approximate")
})

test_that("the default Cauchy alternative counts both tied extremes", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.0")
  # For two treated units, the six possible sums are 1, 1, 2, 2, 3, 3.
  # The observed 3 and the reflected 1 are each one unit from the mean.
  d <- data.frame(y = c(0, 1, 1, 2), z = c(0, 0, 1, 1))
  fit <- riposte_test(y ~ z, d, representations = list(raw = identity),
                      statistic = "cauchy", engine = "saddlepoint")
  expect_equal(fit$component_p, c(raw = 4 / 6))
  expect_equal(fit$p.value, 4 / 6)
})
