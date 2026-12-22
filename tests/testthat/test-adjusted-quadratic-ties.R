# Four schools, two treated. AC is observed. A fixed ridge penalty avoids
# tuning on just two controls. We refit on each assignment's control pair.
# For control differences dx, dy, the slope is dx * dy / (dx^2 + 1).
# The intercept cancels when centering the residuals in the one block.
school_refits <- function() {
  block <- factor(rep(1, 4))
  G <- enumerate_assignments(block)
  # The enumeration starts AB, AC, AD, BC, BD, CD.
  G <- observed_first(G, 2)
  riposte_residual_perm_stats(
    y = c(1.25, 2.25, 3.25, 6.25), X = matrix(0:3), block = block,
    draws = G, learner = riposte_ridge_learner(lambda = 0.5)
  )$stats
}

test_that("all six adjusted quadratic statistics tie in either draw order", {
  sums <- school_refits()
  # AC, AB, AD, BC, BD, CD. For AC the controls are B and D, so the
  # adjusted sum is -2 - (8/5) * (-1). Verify the five independent
  # contrasts before using the fact that they span all centered columns.
  expect_equal(unname(sums[, "raw"]), c(-0.4, 0, 1, -1, 1.2, 2))
  expect_equal(qr(scale(sums, scale = FALSE))$rank, 5L)

  # Each quadratic is 5 times a diagonal of the projection that subtracts
  # the mean of six rows (the sample covariance uses divisor 5).
  # Thus all six equal 5 * (1 - 1/6). The inclusive upper tail is one.
  for (idx in list(1:6, c(1, 6:2))) {
    fit <- riposte_adjusted_combination(sums[idx, ], "quadratic",
                                        riposte_screen_control())$result
    expect_equal(fit$df, 5L)
    expect_equal(fit$statistic, 25 / 6, tolerance = 1e-10)
    expect_equal(fit$p.value, 1, tolerance = 0, info = paste(idx, collapse = " "))
  }
})

test_that("adjusted min-p counts quadratic ties in the component and final tests", {
  sums <- school_refits()
  # In order AC, AB, AD, BC, BD, CD the smallest mid-p numerators
  # (twice the number more extreme plus the number tied) are 5,1,1,1,5,1.
  # The minima come from raw, mean distance, max distance, Huber, Huber
  # and raw, respectively. The quadratic mid-p is 6/12 for every row.
  # With AC observed all six minima qualify. With AB only four qualify.
  for (idx in list(1:6, c(1, 6:2), c(2, 1, 3:6))) {
    ac <- idx[1] == 1
    expected_min <- if (ac) { 5/12 } else { 1/12 }
    expected_p <- if (ac) { 1 } else { 4/6 }
    for (include in c(FALSE, TRUE)) {
      label <- paste("order", paste(idx, collapse = " "), "quadratic", include)
      fit <- riposte_adjusted_combination(
        sums[idx, ], "minp", riposte_screen_control(), minp_quadratic = include
      )$result
      if (include) {
        expect_equal(fit$component_p[["quadratic"]], 1/2, info = label)
      }
      expect_equal(fit$statistic, expected_min, info = label)
      expect_equal(fit$p.value, expected_p, tolerance = 0, info = label)
    }
  }
})

test_that("repeated draws tie by frequency and count with their multiplicities", {
  sums <- school_refits()
  # With six distinct rows and five independent contrasts, the projection
  # averages within each identical group of f rows, then subtracts the
  # overall mean. Its diagonal is 1/f - 1/N. The four less frequent
  # pairs tie for the largest quadratic. BD and CD occur once more each.
  for (copies in c(1L, 333L)) {
    idx <- c(rep(1:6, copies), 5L, 6L)
    N <- length(idx)
    q <- riposte_adjusted_combination(sums[idx, ], "quadratic",
                                      riposte_screen_control())$result
    m <- riposte_adjusted_combination(sums[idx, ], "minp",
                                      riposte_screen_control(), minp_quadratic = TRUE)$result
    expect_equal(q$df, 5L)
    expect_equal(q$statistic, (N - 1) * (1/copies - 1/N), tolerance = 1e-10)
    expect_equal(q$p.value, 4 * copies / N, tolerance = 0, info = paste("N =", N))
    # Here the quadratic supplies AC's minimum. In AC, AB, AD, BC, BD, CD
    # order the minima, multiplied by 2N, are 4, 1, 1, 1, 10, 4 for N = 8
    # and 1332, 333, 333, 333, 1668, 334 for N = 2000. Only the copies
    # of BD exceed AC. Both copies of CD tie AC when N = 8.
    expect_equal(m$component_p[["quadratic"]], 2 * copies / N, info = paste("N =", N))
    expect_equal(m$statistic, 2 * copies / N, info = paste("N =", N))
    expect_equal(m$p.value, (5 * copies + 1) / N, tolerance = 0, info = paste("N =", N))
  }
})

test_that("four of six adjusted quadratics tie for the largest value at rank two", {
  # The centered columns x and y are orthogonal, with squared lengths
  # 4 and 6. Replacing x by x + y preserves their span. With six rows
  # the quadratic is 5 * (x^2/4 + y^2/6), hence 25/12 for the first
  # four rows and 5/6 for the other two. Only the first four tie for the largest value.
  x <- c(1, 1, -1, -1, 0, 0)
  y <- c(1, -1, 1, -1, 1, -1)
  sums <- cbind(raw = x + y, other = y)
  q <- riposte_adjusted_combination(sums, "quadratic", riposte_screen_control())$result
  m <- riposte_adjusted_combination(sums, "minp", riposte_screen_control(),
                                    minp_quadratic = TRUE)$result
  expect_equal(q$df, 2L)
  expect_equal(q$statistic, 25/12)
  expect_equal(q$p.value, 4/6, tolerance = 0)
  expect_equal(m$component_p[["quadratic"]], 2/6)
})

test_that("adjustment preserves a small genuine difference between quadratic values", {
  # A single centered column gives two exact pairs of opposite values.
  # Squaring ties the signs, but only the larger pair belongs in the tail.
  larger <- 1 + 2^-45
  sums <- cbind(raw = c(larger, 1, -1, -larger))
  q <- riposte_adjusted_combination(sums, "quadratic", riposte_screen_control())$result
  m <- riposte_adjusted_combination(sums, "minp", riposte_screen_control(),
                                    minp_quadratic = TRUE)$result
  expect_equal(q$p.value, 2/4, tolerance = 0)
  expect_equal(m$component_p[["quadratic"]], 1/4)
  expect_equal(m$p.value, 2/4, tolerance = 0)
})

test_that("riposte_test counts ties after adjusting unequal schools", {
  # Supply CD and AB after the observed AC to avoid depending on the RNG.
  # Only the generator is replaced. The package aggregates pupils and
  # refits the regression on each control pair.
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  # Keep the observation and both redraws in the same batch.
  old <- options(riposte.batch_entries = 12L)
  on.exit(options(old), add = TRUE)
  n <- c(2, 3, 4, 6)
  pupils <- data.frame(
    school = rep(LETTERS[1:4], n), z = rep(c(1, 0, 1, 0), n), x = rep(0:3, n),
    y = c(1, 1.5, 2, 2.25, 2.5, 2.875, 3.125, 3.375, 3.625,
          5.625, 5.875, 6.125, 6.375, 6.625, 6.875)
  )
  school_draws <- function(z, block) {
    expect_equal(z, c(1, 0, 1, 0))
    function(b) {
      expect_equal(b, 2)
      cbind(c(0, 0, 1, 1), c(1, 1, 0, 0))
    }
  }
  testthat::local_mocked_bindings(riposte_draw_generator = school_draws)
  fit <- riposte_test(y ~ z, pupils, clusters = "school", adjust = ~ x,
                      learner = riposte_ridge_learner(0.5),
                      statistic = "quadratic", nresample = 2)
  # Three assignments span two centered directions. Q = 2 * (1 - 1/3).
  expect_equal(fit$df, 2L)
  expect_equal(fit$statistic, 4/3, tolerance = 1e-10)
  expect_equal(fit$p.value, 1, tolerance = 0)
})

test_that("the adjusted quadratic uses the same ordered variance rule as the unadjusted test", {
  # The second and third sums differ by 2 * d * e. The share left
  # unexplained by the second alone is at most 4*d^2*4/6 < 2^-26.
  # Keep a and whichever of b and c3 comes first. The score order
  # matters here even though the order of the draws must not.
  x <- c(1, 1, -1, -1, 0, 0)
  y <- c(1, -1, 1, -1, 1, -1)
  e <- c(1, -1, -1, 1, 0, 0)
  d <- 2^-18
  sums <- cbind(a = x + y, b = y + d * e, c3 = y - d * e)
  for (j in 2:3) {
    # The first two columns span the same space as a and the
    # residual after removing a from the second. Their squared
    # lengths are 10 and 6 - 36/10 + 4*d^2, respectively.
    a <- sums[, 1]
    residual <- sums[, j] - (6/10) * a
    q <- 5 * (a^2/10 + residual^2/(6 - 36/10 + 4*d^2))
    ordered <- sums[, c(1, j, 5 - j)]
    for (idx in list(1:6, c(1, 6:2))) {
      fit <- riposte_adjusted_combination(ordered[idx, ], "quadratic",
                                          riposte_screen_control())$result
      expect_equal(fit$df, 2L)
      expect_equal(fit$statistic, q[1], tolerance = 1e-12)
      expect_equal(fit$p.value, mean(q >= q[1]), tolerance = 0)
    }
  }
})
