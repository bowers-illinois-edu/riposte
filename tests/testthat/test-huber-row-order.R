# In Huber's score we need the median of the absolute deviations.
# Two different deviations can round to the same R number even if the
# original outcomes are unambiguous. Keep their exact order for the median.
test_that("both middle positions use the order of the fractions", {
  M <- gmp::as.bigz(10)^18
  x <- gmp::as.bigq(M + 1:6, M)
  expect_true(riposte_exact_median(x[c(5, 1, 4, 3, 2)]) == x[3])
  # Move each of the two middle values past its outside neighbor in turn.
  for (idx in list(c(1, 3, 2, 4, 5, 6), c(1, 2, 3, 5, 4, 6))) {
    expect_true(riposte_exact_median(x[idx]) == (x[3] + x[4]) / 2)
  }
  tied <- gmp::as.bigq(c(-7, -7, 2, 2, 3, 9), 3)
  expect_true(riposte_exact_median(tied) == gmp::as.bigq(2, 3))
})

test_that("reordering the same people preserves Huber scores and the minimum-p test", {
  # Adapted from fastRI/dev/riposte-fixed/test-median.R. Treat one of
  # five in each block. Hold all 25 assignments fixed, including the
  # observed assignment in column one, so sampling cannot obscure a tie.
  b <- factor(rep(1:2, each = 5))
  y <- rep(c(1, 2, 1e18, 1e18, 3e18), 2)
  G <- rbind(diag(5)[, rep(1:5, 5)], diag(5)[, rep(1:5, each = 5)])
  observed <- which(G[1, ] == 1 & G[7, ] == 1)
  G <- G[, c(observed, setdiff(seq_len(25), observed))]

  # The test helper also sorts rounded deviations. Override its Huber
  # scores using the known order 0, 0, M-2, M-1, 2M. Only 2M is capped.
  q <- gmp::as.bigq
  M <- q(gmp::as.bigz(10)^18)
  outcome <- c(q(1), q(2), M, M, 3 * M)
  scaled <- (outcome - M) / (q(14826, 10000) * (M - 2))
  scaled[5] <- q(1345, 1000)
  truth <- exact_scores_all(c(outcome, outcome), b)
  truth$huber <- rep(scaled - sum(scaled) / 5, 2)
  expect_s3_class(truth$huber, "bigq")
  expect_length(truth$huber, 10)
  P <- exact_member_p(truth, b, G)
  expected <- exact_minp_p(P)
  expect_equal(expected, 11 / 25, tolerance = 0)

  orders <- list(1:10, c(2, 1, 3:10), c(2, 1, 3:5, 7, 6, 8:10),
                 10:1, c(1, 6, 7, 2, 3, 8, 4, 9, 5, 10))
  for (ix in orders) {
    des <- riposte_read_outcomes(list(y = y[ix], z = G[ix, 1], block = b[ix]))
    scores <- riposte_exact_scores(des$yq, des$y, des$block)
    expect_s3_class(scores$huber, "bigq")
    expect_length(scores$huber, 10)
    expect_true(all(scores$huber == truth$huber[ix]))
    fit <- riposte_test_exact(des, riposte_reps_default(), G[ix, ], "minp",
                              riposte_screen_control(), minp_quadratic = TRUE)
    expect_equal(fit$component_p, P[1, ], tolerance = 1e-14)
    expect_equal(fit$p.value, expected, tolerance = 0)
  }
})
