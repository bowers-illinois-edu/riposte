# We treat the person with the highest outcome. At 16 decimal places
# the lead is h = 1e-16. At the default 15 significant digits we have
# a tie instead. The reference in helper-exact.R also converts fractions
# to R numbers before ranking, so use the four outcomes directly here.
close_outcomes <- function() {
  data.frame(y = c(0.5000000000000001, 0.5, 0, 0.1), z = c(1, 0, 0, 0))
}

test_that("a real tie and a nearby distinct value coexist within each block", {
  # In the first block the outcomes are B+h, B, B, 0. Negating them
  # in the second block exchanges the minimum and maximum. The two
  # copies of B must share a rank even when B+h sorts between them.
  B <- gmp::as.bigq(1, 2)
  h <- gmp::as.bigq(1, gmp::as.bigz(10)^16)
  first <- c(B + h, B, B, gmp::as.bigq(0))
  y <- c(first, -first)
  block <- factor(rep(1:2, each = 4))

  # The first person's three distances are h, h and B+h.
  # Each person at B has distances h, 0 and B. The last has
  # distances B+h, B and B. Reflection preserves every distance.
  ranks <- gmp::as.bigq(c(8, 5, 5, 2), 2)
  sums <- c(B + 3 * h, B + h, B + h, 3 * B + h)
  far <- c(B + h, B, B, B + h)
  center <- function(v) { v - sum(v) / 4 }
  expected <- list(
    rank = c(center(ranks), -center(ranks)),
    mean_dist = rep(center(sums / 3), 2),
    max_dist = rep(center(far), 2),
    mean_rank_dist = rep(center(gmp::as.bigq(c(6, 3, 3, 6), 3)), 2)
  )
  for (i in list(1:8, c(2, 6, 1, 5, 3, 7, 4, 8))) {
    scores <- riposte_exact_scores(y[i], as.numeric(y[i]), block[i])
    for (nm in names(expected)) {
      expect_s3_class(scores[[nm]], "bigq")
      expect_length(scores[[nm]], length(i))
      expect_true(all(scores[[nm]] == expected[[nm]][i]), info = nm)
    }
  }
})

# With h > 0 the sums of distances in the original row order are
# 0.9+3h, 0.9+h, 1.1+h, 0.9+h. Only the two endpoints reach the
# observed sum. They tie on maximum distance and mean rank distance.
# Only the treated unit reaches rank 4. poly2 = rank/5 and S2 = rank-1.
order_reps <- function() {
  c(riposte_reps_default()[c("rank", "mean_dist", "mean_rank_dist", "max_dist")],
    riposte_poly_reps(2), riposte_stephenson_reps(2))
}

check_order_draws <- function(sampler) {
  d <- close_outcomes()
  d$b <- factor(rep(1, 4))
  for (i in list(1:4, 4:1)) {
    rows <- d[i, ]
    # Count the actual draws for each order, including repeated choices
    # of the observed person. The same seed can select different people.
    G <- if (sampler == "fastRI") {
      sampler_columns(rows, 39L, 719L)
    } else {
      draws_for_seed(rows$z, rows$b, 39L, 719L)
    }
    treated <- i[which(G == 1, arr.ind = TRUE)[, 1]]
    high <- mean(treated == 1)
    ends <- mean(treated %in% c(1, 3))
    fit <- riposte_test(y ~ z, rows, decimals = 16, representations = order_reps(),
                        alternative = "greater", sampler = sampler,
                        minp = riposte_minp_control(pvalue = "randomization"),
                        nresample = 39L, seed = 719L)
    expected <- c(rank = high, mean_dist = ends, mean_rank_dist = ends,
                  max_dist = ends, poly2 = high, S2 = high)
    expect_equal(fit$component_p, expected, tolerance = 1e-14)
  }
}

test_that("permutation uses the recorded order for ranks and distances", {
  check_order_draws("riposte")
})

test_that("the fastRI sampler uses the same ranking and distance rules", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  check_order_draws("fastRI")
})

test_that("the upper-tail distance tests count both endpoints in either row order", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  d <- close_outcomes()
  for (i in list(1:4, 4:1)) {
    for (nm in c("mean_dist", "mean_rank_dist", "max_dist")) {
      fit <- riposte_test(y ~ z, d[i, ], decimals = 16, engine = "enumerate",
                          statistic = "cauchy", alternative = "greater",
                          representations = riposte_reps_default()[nm])
      expect_equal(fit$p.value, 2 / 4, tolerance = 0, info = nm)
    }
  }
})

test_that("the default two-sided min-p test uses the same four minima after sorting", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  # Each column treats one person in the original order. For example,
  # the centered ranks are 1.5, 0.5, -1.5, -0.5. The two endpoints
  # share the largest absolute rank departure, giving mid-p = 1/4.
  # Raw, rank and mean distance span all three centered contrasts,
  # so the quadratic is 3 for each choice of the treated person.
  mid <- rbind(
    raw            = c(3, 5, 1, 7),
    rank           = c(2, 6, 2, 6),
    mean_dist      = c(7, 4, 1, 4),
    mean_rank_dist = c(4, 4, 4, 4),
    max_dist       = c(4, 7, 4, 1),
    huber          = c(3, 5, 1, 7),
    quadratic      = c(4, 4, 4, 4)
  ) / 8
  minima <- apply(mid, 2, min)
  d <- close_outcomes()
  for (j in 1:4) {
    d$z <- as.integer(1:4 == j)
    for (i in list(1:4, 4:1)) {
      fit <- riposte_test(y ~ z, d[i, ], decimals = 16, engine = "enumerate")
      expect_equal(fit$component_p, mid[, j], tolerance = 1e-14)
      expect_equal(fit$p.value, mean(minima <= minima[j]), tolerance = 0)
    }
  }
})

test_that("recording both high outcomes as 0.5 preserves their tie", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  d <- close_outcomes()
  # Now all four sums of distances reach the observed 0.9.
  # Both people at 0.5 and the one at 0 have maximum distance 0.5.
  for (places in list(NULL, 1L)) {
    fit <- riposte_test(y ~ z, d, decimals = places, engine = "enumerate",
                        representations = order_reps(), alternative = "greater",
                        minp = riposte_minp_control(pvalue = "randomization"))
    expected <- c(rank = 2, mean_dist = 4, mean_rank_dist = 4,
                  max_dist = 3, poly2 = 2, S2 = 2) / 4
    expect_equal(fit$component_p, expected, tolerance = 1e-14)
  }
})

test_that("renaming schools preserves the order of their exact means", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  # The treated school has mean (1 + 1e-16)/2 = 0.5 + 5e-17.
  # All pupil outcomes are distinct at the default recording precision.
  # The same four minima apply because the gap is still positive.
  d <- data.frame(y = c(1, 1e-16, 0.5, 0, 0.1), z = c(1, 1, 0, 0, 0))
  # riposte computes polynomial scores differently for noninteger zeta.
  # Both versions increase with rank, including the negative scores
  # that emphasize the lower tail. S3 = choose(rank - 1, 2) also has
  # a unique maximum at rank 4.
  reps <- c(order_reps(), riposte_stephenson_reps(3),
            list(top = riposte_poly_reps(2.5)[[1]],
                 bottom = riposte_poly_reps(2.5, tail = "lower")[[1]]))
  for (school in list(c(1, 1, 2, 3, 4), c(2, 2, 1, 3, 4))) {
    fit <- riposte_test(y ~ z, d, clusters = school, engine = "enumerate")
    expect_equal(fit$p.value, 3 / 4, tolerance = 0)
    upper <- riposte_test(y ~ z, d, clusters = school, engine = "enumerate",
                          representations = reps, alternative = "greater",
                          minp = riposte_minp_control(pvalue = "randomization"))
    expected <- c(rank = 1, mean_dist = 2, mean_rank_dist = 2,
                  max_dist = 2, poly2 = 1, S2 = 1, S3 = 1, top = 1, bottom = 1) / 4
    expect_equal(upper$component_p, expected, tolerance = 1e-14)
  }
})
