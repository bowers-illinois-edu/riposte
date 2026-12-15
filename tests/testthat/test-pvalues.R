## test-pvalues.R
##
## The statistical content: the mid-p value must be strictly inside (0, 1) so the
## Cauchy transform never reaches a pole (the bug the spec calls out --- a plain
## permutation p-value can hit exactly 1, which a naive clamp turns into a huge
## negative term that swamps the average). The ACAT term must reproduce the plain
## tan transform away from the poles and stay finite at them.

test_that("mid-p values are strictly inside (0, 1)", {
  set.seed(1)
  v <- rnorm(200)
  p <- riposte_midp(v)
  expect_true(all(p > 0 & p < 1))
  ## extremes: the most extreme |v| gets 0.5/n, the least gets (n - 0.5)/n
  n <- length(v)
  expect_equal(min(p), 0.5 / n)
  expect_equal(max(p), (n - 0.5) / n)
})

test_that("mid-p ranks by |v|: larger magnitude -> smaller p", {
  v <- c(0.1, -3, 2, -0.5)
  p <- riposte_midp(v)
  expect_equal(order(p), order(abs(v), decreasing = TRUE))
})

test_that("mid-p keeps the Cauchy transform finite where a plain p-value would not", {
  ## a statistic vector whose least extreme entry would get a plain two-sided
  ## p-value of exactly 1; mid-p keeps it inside (0, 1) so tan() is finite
  v <- c(5, 4, 3, 0)
  p <- riposte_midp(v)
  expect_true(all(is.finite(tan((0.5 - p) * pi))))
})

test_that("the Cauchy combination survives a representation sitting at the plain-p pole", {
  ## column 1's observed value (row 1) is the LEAST extreme (|T| = 0), so its plain
  ## two-sided permutation p-value is exactly 1 -- the pole where tan() diverges.
  ## The mid-p the Cauchy uses keeps it strictly inside (0, 1), so the combination
  ## stays finite where a clamp-on-the-plain-p combiner would blow up.
  Tmat <- cbind(c(0, 1, -2, 3, -1, 2), c(1.5, -0.3, 0.7, -1.1, 0.2, -0.8))
  res <- riposte:::riposte_cauchy_from_T(Tmat)
  expect_true(is.finite(res$statistic))
  expect_true(res$p.value > 0 && res$p.value <= 1)

  plain_p <- mean(abs(Tmat[, 1]) >= abs(Tmat[1, 1]))   # the observed is least extreme
  expect_equal(plain_p, 1)                             # exactly at the pole
  clamp_term <- tan((0.5 - pmin(plain_p, 1 - 1e-15)) * pi)
  expect_gt(abs(clamp_term), 1e10)                     # a clamp would diverge here

  midp_obs <- riposte_midp(Tmat[, 1])[1]               # mid-p stays interior
  expect_true(midp_obs > 0 && midp_obs < 1)
  expect_lt(abs(riposte_acat_term(midp_obs)), 10)      # and its transform is bounded
})

test_that("acat_term equals tan((0.5 - p) pi) away from the poles", {
  p <- c(0.2, 0.5, 0.8)
  expect_equal(riposte_acat_term(p), tan((0.5 - p) * pi))
})

test_that("acat_term stays finite at the poles via the small-/large-p limits", {
  expect_true(is.finite(riposte_acat_term(1e-300)))
  expect_true(is.finite(riposte_acat_term(1 - 1e-16)))
  ## sign is right: tiny p -> large positive, p near 1 -> large negative
  expect_gt(riposte_acat_term(1e-8), 0)
  expect_lt(riposte_acat_term(1 - 1e-8), 0)
})

test_that("treated sums equal in the recorded decimals count as ties", {
  ## 0.1 + 0.2 is 0.30000000000000004 in R, while 0.3 is stored as
  ## 0.29999999999999998890. With outcomes 0.1, 0.2, 0.3, and 0 and two of the
  ## four units treated, treating the units with 0.1 and 0.2 gives the same
  ## treated sum in the data as treating the units with 0.3 and 0, and R's
  ## sums differ. A tied re-randomization must count as tied; if R's rounding
  ## put it below the observed sum, the p-value would not be the one the data
  ## give. Through 0.0.0.9017 riposte tied such values with a tolerance on a
  ## bare vector. Jake decided on 2026-12-14 that riposte compare the treated
  ## sums exactly instead (PLAN_exact_ties_2026-12-14.md), so the tie now comes
  ## from riposte_exact_pvalues(), and riposte_midp() compares a bare vector as
  ## R stores it.
  skip_if_not_installed("gmp")
  y <- c(0.1, 0.2, 0.3, 0)
  block <- factor(rep(1, 4))
  G <- combn(4, 2, function(units) { as.numeric(1:4 %in% units) })  # all 6 assignments
  P <- riposte:::riposte_exact_pvalues(y, block, G, list(raw = riposte_reps_default()$raw))
  first_two <- which(G[1, ] == 1 & G[2, ] == 1)
  last_two <- which(G[3, ] == 1 & G[4, ] == 1)
  expect_identical(P[first_two, "raw"], P[last_two, "raw"])
  ## the two sums sit at their null mean, 0.3, so the other four assignments
  ## are more extreme and these two tie: (4 + 0.5 x 2) / 6
  expect_equal(unname(P[first_two, "raw"]), (4 + 0.5 * 2) / 6)
  ## values farther apart than rounding are not ties
  expect_lt(riposte_midp(c(0.3, 0.3 + 1e-6), "greater")[2],
            riposte_midp(c(0.3, 0.3 + 1e-6), "greater")[1])
})
