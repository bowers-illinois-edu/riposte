# fastRI 0.1.1 computes both tails exactly with one treated unit
# or one control. The combined Cauchy test still uses an approximation.
test_that("both ends of the Huber scores count in the default Cauchy test", {
  skip_if_not_installed("fastRI", "0.1.1")
  # With outcomes 1:22 the Huber scores come in opposite pairs.
  # Their exact mean is zero. Only the two ends are as far from
  # zero as person 1, whether that person is treated or omitted.
  y <- 1:22
  h <- riposte_huber(y)
  expect_identical(h, -rev(h))
  expect_equal(sum(abs(h) >= abs(h[1])), 2)
  # For both mean distance scores the two endpoints score 11.
  # The average is 23/3. The smallest score, 121/21, lies closer.
  # Maximum distances run from 11 to 21 twice, so both ends of
  # this range tie at distance 5 from 16.
  expected <- c(raw = 2, rank = 2, mean_dist = 2, mean_rank_dist = 2,
                max_dist = 4, huber = 2) / 22
  combined <- stats::pcauchy(mean(stats::qcauchy(expected)))
  for (order in list(y, rev(y), c(1, 22, 2:21))) {
    for (z in list(as.numeric(y == 1), as.numeric(y != 1))) {
      d <- data.frame(y = y[order], z = z[order])
      fit <- riposte_test(y ~ z, d, statistic = "cauchy", engine = "saddlepoint")
      expect_equal(fit$component_p, expected, tolerance = 0)
      expect_equal(fit$p.value, combined, tolerance = 1e-14)
    }
  }
})

test_that("the screen and direct Cauchy test retain the tied Huber extremes", {
  skip_if_not_installed("fastRI", "0.1.1")
  # Rank and Huber scores are proportional here. With the lower
  # cap the three largest deviations at each end exceed
  # 1.4826 * 5.5 = 8.1543. Keep all six in the clipped tail.
  d <- data.frame(y = 1:22, z = as.numeric(1:22 == 1))
  calls <- 0L
  clipped <- function(y) {
    calls <<- calls + 1L
    riposte_huber(y, k = 1)
  }
  reps <- list(rank = riposte_rank, flat = function(x) { rep(3, length(x)) },
               clipped = clipped, bounded = riposte_huber)
  expected <- c(rank = 2/22, clipped = 6/22, bounded = 2/22)
  for (method in c("cauchy", "screen")) {
    calls <- 0L
    fit <- riposte_test(y ~ z, d, statistic = method, representations = reps,
                        screen = riposte_screen_control("threshold", threshold = 10),
                        engine = "saddlepoint")
    expect_identical(fit$combination, "cauchy")
    expect_identical(fit$dropped, "flat")
    expect_identical(calls, 1L)
    expect_equal(fit$component_p, expected, tolerance = 0)
    expect_equal(fit$p.value, stats::pcauchy(mean(stats::qcauchy(expected))),
                 tolerance = 1e-14)
  }
})

test_that("subtracting a block mean cannot add an extra extreme score", {
  skip_if_not_installed("fastRI", "0.1.1")
  # Scores sum to 6 exactly. Only zero and the two 2s are one
  # unit from the mean. Subtracting 1 rounds 2^-54 - 1 to -1.
  # Compute the representation once, after reading the outcomes.
  d <- data.frame(y = 1:6, z = as.numeric(1:6 == 1))
  calls <- 0L
  custom <- function(y) {
    calls <<- calls + 1L
    c(0, 2, 2^-54, 1/4 - 2^-54, 7/4, 2)[y]
  }
  expected <- c(custom = 3/6, rank = 2/6)
  for (method in c("cauchy", "screen")) {
    calls <- 0L
    fit <- riposte_test(y ~ z, d, representations = list(custom = custom, rank = riposte_rank),
                        statistic = method, engine = "saddlepoint",
                        screen = riposte_screen_control("threshold", threshold = 1))
    expect_identical(calls, 1L)
    expect_identical(fit$combination, "cauchy")
    expect_equal(fit$component_p, expected, tolerance = 0)
    expect_equal(fit$p.value, stats::pcauchy(mean(stats::qcauchy(expected))),
                 tolerance = 1e-14)
  }
})

test_that("a unique minimum stays unique in each randomized block", {
  skip_if_not_installed("fastRI", "0.1.1")
  # In each block only the first unit has score zero. Subtracting
  # the block mean rounds both 0 and 1e-18 to the same value.
  # One of 4 * 4 assignments attains the minimum, four attain the
  # maximum. Swapping treatment and control reverses the tail.
  d <- data.frame(y = rep(c(0, 1e-18, 1, 1), each = 2),
                  b = rep(1:2, 4))
  for (side in c("less", "greater")) {
    d$z <- as.numeric(if (side == "less") { d$y == 0 } else { d$y != 0 })
    fit <- riposte_test(y ~ z | b, d, representations = list(raw = identity),
                        statistic = "cauchy", engine = "saddlepoint", alternative = side)
    expect_equal(fit$component_p, c(raw = 1/16), tolerance = 1e-14)
    expect_equal(fit$p.value, 1/16, tolerance = 1e-14)
  }
})

test_that("a fixed treated block cannot hide an interior Cauchy tail", {
  skip_if_not_installed("fastRI", "0.1.1")
  # The treated sum equals its permutation mean. Giving treatment
  # to everyone in another block adds a constant to every sum.
  # Adding it in R before comparing sums would erase the differences.
  d <- data.frame(y = c(-1, 0, 0, 1), b = 1, z = c(0, 1, 1, 0))
  plus <- rbind(d, data.frame(y = c(0, 1e18), b = 2, z = 1))
  upper <- function(dat) {
    riposte_test(y ~ z | b, dat, representations = list(raw = identity),
                 statistic = "cauchy", engine = "saddlepoint",
                 alternative = "greater")$component_p[["raw"]]
  }
  # The approximation at the center is 1/2. The exact tail is 4/6.
  reference <- upper(d)
  expect_equal(reference, 1/2, tolerance = 1e-12)
  expect_equal(upper(plus), reference, tolerance = 1e-12)
})

test_that("a randomized pair can be constant for just one representation", {
  skip_if_not_installed("fastRI", "0.1.1")
  # Everyone in block 2 receives treatment. In block 3 treatment
  # varies but both raw scores are equal. Neither block changes the
  # upper-tail approximation of 1/2 at the mean for the raw scores.
  d <- data.frame(y = c(-1, 0, 0, 1, 0, 1e18, 1e18, 1e18),
                  b = rep(1:3, c(4, 2, 2)), z = c(0, 1, 1, 0, 1, 1, 1, 0))
  # For this second representation only the randomized pair matters.
  # The observed score is the maximum. One of two choices attains it.
  first <- function(y) {
    if (length(y) == 2L) { c(2, 0) } else { rep(0, length(y)) }
  }
  fit <- riposte_test(y ~ z | b, d, representations = list(raw = identity, first = first),
                      statistic = "cauchy", engine = "saddlepoint", alternative = "greater")
  expect_equal(fit$component_p, c(raw = 1/2, first = 1/2), tolerance = 1e-12)
  expect_equal(fit$p.value, 1/2, tolerance = 1e-12)
})

test_that("the two extreme outcomes tie even with an older fastRI", {
  skip_if_not_installed("fastRI")
  # The mean is 1. R rounds (1/49) * 49 below 1 on some machines.
  # With the one person scoring 2 treated, include the person
  # scoring 0 in the opposite tail as well.
  d <- data.frame(y = c(0, rep(1, 47), 2), z = c(rep(0, 48), 1))
  fit <- riposte_test(y ~ z, d, representations = list(raw = identity),
                      statistic = "cauchy", engine = "saddlepoint")
  expect_equal(fit$component_p, c(raw = 2/49), tolerance = 1e-13)
  expect_equal(fit$p.value, 2/49, tolerance = 1e-13)
})

test_that("a common shift in a varying pair preserves the interior approximation", {
  skip_if_not_installed("fastRI", "0.1.1")
  # The first pair always receives treatment. The other two pairs
  # give four possible sums apart from a constant.
  # These are 0, 1/32, 1 and 33/32.
  # We observe 1/32. Near 9e14 R stores consecutive numbers 1/8 apart.
  # A common shift can hide 1/32 in a total, but both members' scores
  # in the shifted pair still differ by exactly one.
  d <- data.frame(y = c(0, 9e14, 0, 1, 0, 1/32),
                  z = c(1, 1, 1, 0, 0, 1), b = rep(1:3, each = 2))
  for (side in c("less", "greater", "two.sided")) {
    tail_p <- function(dat) {
      fit <- riposte_test(y ~ z | b, dat, representations = list(raw = identity),
                          engine = "saddlepoint", statistic = "cauchy",
                          alternative = side)
      c(component = fit$component_p[["raw"]], combined = fit$p.value)
    }
    # We compare the same approximation before and after the shift.
    # The exact inclusive lower tail here would be 2/4.
    reference <- tail_p(d)
    expect_true(all(is.finite(reference) & reference > 0 & reference < 1))
    for (shift in c(9e14, -9e14)) {
      shifted <- d
      shifted$y[3:4] <- shifted$y[3:4] + shift
      expect_equal(tail_p(shifted), reference, tolerance = 1e-12)
      expect_equal(tail_p(shifted[6:1, ]), reference, tolerance = 1e-12)
    }
  }
})
