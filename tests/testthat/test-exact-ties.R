## test-exact-ties.R
##
## The statistical content: a randomization p-value counts the assignments
## whose statistic is greater than the observed one and, for a mid-p value,
## half of those whose statistic equals it. Those counts must be the counts in
## the data as the researcher recorded them. R stores most decimals inexactly
## and rounds when it adds, so two treated sums that are equal in the data can
## differ in R, and two that differ by a cent can look equal next to a large
## total. Jake decided on 2026-12-14 that riposte follow our CMRSS fork of
## RIQITE: outcomes become whole numbers at their recorded precision, R
## computes the sums, and gmp settles every comparison that R's rounding could
## have reversed (PLAN_exact_ties_2026-12-14.md). These tests compare riposte
## with answers computed exactly in helper-exact.R, which shares no code with
## riposte's exact comparisons.
##
## The functions under test (PLAN_exact_ties_2026-12-14.md):
##   riposte_exact_outcomes(y, decimals = NULL): list(value, reading). `value`
##     holds each outcome as an exact fraction (gmp): the decimal R prints at
##     15 significant digits, or the outcome rounded to `decimals` places when
##     the user states them. `reading` says in words which was used.
##   riposte_exact_pvalues(y, block, draws, representations, alternative, rule,
##     decimals): a matrix, one row per column of `draws` and one column per
##     representation, of each treated sum's mid-p value (rule = "midp") or
##     randomization p-value (rule = "randomization") among all the columns.
##   riposte_exact_quadratic(y, block, draws, representations, decimals):
##     list(kept, midp, randp) for the quadratic combination by Jake's rule of
##     2026-12-14: sums taken in the order listed, each kept only if the share
##     of its null variance not explained by the sums already kept exceeds
##     2^-26, then c' Sigma^-1 c computed exactly at every column of `draws`.

skip_if_not_installed("gmp")

test_that("each outcome is read as the decimal R prints at 15 significant digits", {
  read <- function(y, ...) { riposte:::riposte_exact_outcomes(y, ...)$value }
  expect_true(all(read(c(12.34, 0.5, 7, -3.1)) == gmp::as.bigq(c(1234, 50, 700, -310), 100)))
  ## a value computed in R as 0.1 + 0.2 is stored as 0.30000000000000004 and
  ## is read as 0.3, so the recorded decimals add as decimals
  expect_true(read(0.1 + 0.2) == gmp::as.bigq(3, 10))
  expect_true(read(0.1) + read(0.2) == read(0.3))
  ## one bad value does not change how the others are read
  expect_true(all(read(c(0.1 + 0.2, 0.25)) == gmp::as.bigq(c(30, 25), 100)))
  ## whole numbers stay whole, large and small, and minus zero is zero
  expect_true(all(read(c(3, -2, 1e11, -0)) == gmp::as.bigq(c(3, -2, 1e11, 0))))
  ## a change of units moves the decimal point and nothing else
  expect_true(all(read(c(1.7, 23.4) * 2.54) == gmp::as.bigq(c(4318, 59436), 1000)))
  ## numbers with no short decimal form: the 15 digits R prints
  set.seed(1)
  y <- rnorm(5)
  expect_true(all(read(y) == exact_read15(y)))
})

test_that("the user can state the decimal places", {
  ## R computes 9.9 - 9.8 as 0.0999999999999996, because subtracting two close
  ## numbers leaves fewer correct digits. A post-minus-pre difference of two
  ## one-decimal scores is a one-decimal number, and the user can say so.
  d <- 9.9 - 9.8
  expect_false(riposte:::riposte_exact_outcomes(d)$value == gmp::as.bigq(1, 10))
  expect_true(riposte:::riposte_exact_outcomes(d, decimals = 1)$value == gmp::as.bigq(1, 10))
  ## the printed description says which reading was used
  expect_match(riposte:::riposte_exact_outcomes(d)$reading, "15 significant digits")
  expect_match(riposte:::riposte_exact_outcomes(d, decimals = 1)$reading, "1 decimal place")
  ## with the places stated, differences of one-decimal scores tie as recorded
  set.seed(2)
  block <- factor(rep(1:2, each = 6))
  pre <- round(runif(12, 0, 10), 1)
  post <- round(pre + rpois(12, 2) / 10, 1)
  G <- enumerate_assignments(block)
  ex <- exact_scores_all(exact_decimals(post - pre, 1), block)
  P <- riposte:::riposte_exact_pvalues(post - pre, block, G, decimals = 1)
  for (nm in names(ex)) {
    expect_identical(P[, nm], exact_pvalues(exact_sums(ex[[nm]], G)), label = nm)
  }
})

test_that("a gift of $1 billion does not tie treated sums that differ by a cent", {
  ## One gift of $1 billion among 99 gifts of about $50, recorded in dollars
  ## and cents. Through 0.0.0.9017 riposte counted sums within $7.50 of each
  ## other as tied here and gave wrong mid-p values at most assignments. In
  ## cents the gifts are whole numbers, so the exact answer needs only
  ## whole-number arithmetic.
  set.seed(5)
  n <- 100
  cents <- round(rlnorm(n, log(5000), 1))
  cents[1] <- 1e11
  block <- factor(rep(1, n))
  z <- sample(rep(0:1, n / 2))
  G <- riposte_block_draws(z, block, 1999)
  twice_departure <- 2 * drop(crossprod(G, cents)) - sum(cents)   # exact in R
  expected <- exact_pvalues(gmp::as.bigq(twice_departure))
  P <- riposte:::riposte_exact_pvalues(cents / 100, block, G,
                                       list(raw = riposte_reps_default()$raw))
  expect_identical(P[, "raw"], expected)
})

test_that("the six default representations give exact p-values for continuous outcomes", {
  ## Outcomes from rnorm() have no short decimal form, so riposte reads the 15
  ## digits R prints. Every assignment of the design is listed, so each assignment's within-block complement is present: its
  ## sums are the negatives of the assignment's, equal in absolute value but
  ## computed by R with different rounding.
  set.seed(7)
  block <- factor(rep(1:2, each = 6))
  y <- rnorm(12)
  G <- enumerate_assignments(block)                     # 400 assignments
  ex <- exact_scores_all(exact_read15(y), block)
  for (alt in c("two.sided", "greater", "less")) {
    for (rule in c("midp", "randomization")) {
      P <- riposte:::riposte_exact_pvalues(y, block, G, alternative = alt, rule = rule)
      for (nm in names(ex)) {
        expect_identical(P[, nm], exact_pvalues(exact_sums(ex[[nm]], G), alt, rule),
                         label = sprintf("%s, %s, %s", nm, alt, rule))
      }
    }
  }
})

test_that("decimal outcomes with ties give exact p-values", {
  ## Poisson counts divided by 10, as if recorded to one decimal place. Many
  ## treated sums are equal in the recorded decimals and differ in R.
  set.seed(8)
  block <- factor(rep(1:2, each = 6))
  y <- rpois(12, 3) / 10
  G <- enumerate_assignments(block)
  ex <- exact_scores_all(exact_decimals(y, 1), block)
  for (rule in c("midp", "randomization")) {
    P <- riposte:::riposte_exact_pvalues(y, block, G, rule = rule)
    for (nm in names(ex)) {
      expect_identical(P[, nm], exact_pvalues(exact_sums(ex[[nm]], G), "two.sided", rule),
                       label = sprintf("%s, %s", nm, rule))
    }
  }
})

test_that("exact p-values do not depend on the units of the outcome", {
  ## A change of units multiplies the recorded decimals by a decimal: inches to
  ## centimetres by 2.54, dollars to thousands of dollars by 0.001. The treated
  ## sums are all multiplied by the same number, so no p-value may change.
  set.seed(9)
  block <- factor(rep(1:2, each = 6))
  G <- enumerate_assignments(block)
  d <- rpois(12, 3) / 10
  base_d <- riposte:::riposte_exact_pvalues(d, block, G)
  for (k in c(1e-3, 2.54, 1e3, 1e6)) {
    expect_identical(riposte:::riposte_exact_pvalues(d * k, block, G), base_d,
                     label = sprintf("y times %g", k))
  }
})

test_that("binary outcomes at 2,000 units give exact p-values", {
  ## With binary outcomes most treated sums tie. A centred binary score is not
  ## a whole number, so R's sums of them are rounded, and nearly every
  ## comparison is between sums equal in the data. The exact answer needs only
  ## the count of treated ones, which R adds without rounding.
  set.seed(12)
  n <- 2000
  block <- factor(rep(1:2, each = n / 2))
  y <- rbinom(n, 1, 0.3)
  z <- unlist(lapply(1:2, function(b) { sample(rep(0:1, n / 4)) }))
  G <- riposte_block_draws(z, block, 499)
  twice_departure <- 2 * drop(crossprod(G, y)) - sum(y)       # exact in R
  P <- riposte:::riposte_exact_pvalues(y, block, G, list(raw = riposte_reps_default()$raw))
  expect_identical(P[, "raw"], exact_pvalues(gmp::as.bigq(twice_departure)))
})

test_that("an assignment and its complement tie at 20,000 units", {
  ## With half of each block treated, the complement of an assignment treats
  ## the units the assignment leaves in control. Its treated sums are the
  ## negatives of the assignment's, so its two-sided p-values are the same. At
  ## large n R's rounding separates the two absolute sums.
  skip_on_cran()
  set.seed(10)
  n <- 20000
  block <- factor(rep(1:2, each = n / 2))
  y <- round(rlnorm(n, 0, 2) * 1000, 2)
  z <- unlist(lapply(1:2, function(b) { sample(rep(0:1, n / 4)) }))
  G0 <- riposte_block_draws(z, block, 20)[, -1]
  G <- cbind(G0, 1 - G0)
  P <- riposte:::riposte_exact_pvalues(y, block, G)
  expect_identical(P[1:20, ], P[21:40, ])
})

test_that("a user's representation is compared exactly as R stores its scores", {
  ## riposte cannot know what a user's function means on paper, so it takes
  ## the scores as R stores them and compares their sums exactly.
  set.seed(11)
  block <- factor(rep(1:2, each = 6))
  y <- rnorm(12)
  third <- function(v) { v / 3 }
  G <- enumerate_assignments(block)
  s <- gmp::as.bigq(rep(0, 12))
  for (ix in split(seq_len(12), block)) {
    sb <- gmp::as.bigq(third(y[ix]))   # as R stores the scores
    s[ix] <- sb - sum(sb) / length(ix)
  }
  P <- riposte:::riposte_exact_pvalues(y, block, G, list(third = third))
  expect_identical(P[, "third"], exact_pvalues(exact_sums(s, G)))
})

test_that("the quadratic combination is computed exactly at every assignment", {
  ## Two assignments with different sums can have the same quadratic value in
  ## exact arithmetic, and R's rounding then makes the two values unequal.
  ## With Poisson outcomes, which tie often, a review of 2026-12-14 found R's
  ## quadratic p-value up to 0.39 from the exact one once no tolerance is used.
  block <- factor(rep(1:2, each = 6))
  G <- enumerate_assignments(block)
  for (seed in 1:3) {
    set.seed(seed)
    y <- rpois(12, 3)
    oracle <- exact_quadratic(exact_scores_all(exact_read15(y), block), block, G)
    res <- riposte:::riposte_exact_quadratic(y, block, G)
    expect_identical(res$kept, oracle$kept)
    expect_identical(res$midp, exact_pvalues(oracle$q, "greater", "midp"))
    expect_identical(res$randp, exact_pvalues(oracle$q, "greater", "randomization"))
  }
  ## continuous outcomes
  set.seed(7)
  y <- rnorm(12)
  oracle <- exact_quadratic(exact_scores_all(exact_read15(y), block), block, G)
  res <- riposte:::riposte_exact_quadratic(y, block, G)
  expect_identical(res$midp, exact_pvalues(oracle$q, "greater", "midp"))
})

test_that("in matched pairs the quadratic leaves out the Huber sum, a multiple of the rank sum", {
  ## In a pair the centred ranks are -0.5 and 0.5 and Huber's psi is -c and c
  ## with c = 1 / 1.4826, so the Huber sum is the rank sum times 2c at every
  ## assignment and adds nothing. The two distance scores and the max distance
  ## are constant within a pair. riposte keeps the raw and rank sums.
  set.seed(3)
  pair <- factor(rep(1:8, each = 2))
  y <- round(rnorm(16), 1)
  G <- riposte_block_draws(rep(c(1, 0), 8), pair, 199)
  oracle <- exact_quadratic(exact_scores_all(exact_read15(y), pair), pair, G)
  res <- riposte:::riposte_exact_quadratic(y, pair, G)
  expect_identical(res$kept, c("raw", "rank"))
  expect_identical(res$midp, exact_pvalues(oracle$q, "greater", "midp"))
})

test_that("the quadratic is within 1e-6 of the value riposte computed through 0.0.0.9017", {
  ## Jake's rule keeps the paper's formula and replaces the eigenvalue cutoff
  ## of the paper's code. The review found the two within 8e-8 of each other.
  set.seed(7)
  block <- factor(rep(1:2, each = 6))
  y <- rnorm(12)
  G <- enumerate_assignments(block)
  oracle <- exact_quadratic(exact_scores_all(exact_read15(y), block), block, G)
  sm <- riposte_score_matrix(y, block)
  mom <- riposte_sw_moments(sm$scores, G[, 1], block)
  old <- riposte:::riposte_quadratic_from_T(crossprod(G, sm$scores), mom$mu, mom$Sigma)
  expect_equal(old$statistic, as.numeric(oracle$q[1]), tolerance = 1e-6)
})

test_that("the exact outcomes and the ones R stores are the same decimals", {
  ## riposte passes the exact fractions to its own representations, and the
  ## numbers R stores to a user's function and to covariance adjustment. An
  ## outcome halfway between two decimals, such as 0.15 with one place, must be
  ## rounded the same way in both.
  y <- c(0.15, 0.35, 0.25, -0.15, -0.04, 1.005, 2.675, 1234.5)
  for (places in list(0, 1, 2, NULL)) {
    read <- riposte:::riposte_exact_outcomes(y, places)
    ## subtracting the two exactly: the stored number is the closest one to the
    ## decimal, so they differ by less than 2^-52 of its size
    gap <- abs(as.numeric(read$value - gmp::as.bigq(read$stored)))
    expect_true(all(gap <= 2^-52 * abs(read$stored)))
  }
})

test_that("the polynomial rank scores are compared as fractions, not as R rounds them", {
  ## With zeta = 2 the score is rank / (n_b + 1), so in blocks of one size its
  ## treated sum is the rank sum divided by 7, and the two representations must
  ## give the same p-values. R stores 1/7, 2/7, ... with rounding, and compared
  ## as stored the sums lose ties that the rank sums have.
  set.seed(12)
  block <- factor(rep(1:2, each = 6))
  y <- round(rnorm(12), 1)
  G <- enumerate_assignments(block)
  for (tail in c("upper", "lower")) {
    reps <- c(list(rank = riposte_rank), riposte_poly_reps(c(2, 5), tail = tail))
    P <- riposte:::riposte_exact_pvalues(y, block, G, reps)
    expect_identical(unname(P[, 2]), unname(P[, "rank"]))
    ## and zeta = 5 against the fourth power of the fraction, written out
    s <- gmp::as.bigq(rep(0, 12))
    for (ix in split(seq_len(12), block)) {
      r <- gmp::as.bigq(rank(y[ix]))
      sb <- if (tail == "upper") { (r / 7)^4 } else { -((7 - r) / 7)^4 }
      s[ix] <- sb - sum(sb) / 6
    }
    expect_identical(unname(P[, 3]), exact_pvalues(exact_sums(s, G)))
  }
})

test_that("rank sums of refit residuals that are equal on paper are equal numbers", {
  ## With covariance adjustment riposte refits the residuals at every assignment.
  ## Their rank sums and mean rank distance sums still tie often. Compute both
  ## exactly from each assignment's residual ranks, in blocks of two sizes, and
  ## ask that riposte separate no tie and merge no two different sums.
  set.seed(13)
  block <- factor(rep(1:3, c(6, 6, 8)))
  y <- rnorm(20)
  X <- cbind(x = y + rnorm(20))
  z <- as.numeric(stats::ave(seq_len(20), block, FUN = function(i) { rep(0:1, length(i) / 2) }))
  G <- riposte_block_draws(z, block, 299L)
  learner <- riposte_ridge_learner()
  reps <- riposte_reps_default()[c("rank", "mean_rank_dist")]
  exact <- vapply(seq_len(ncol(G)), function(g) {
    e <- y - learner(X, y, G[, g] == 0)
    total <- gmp::as.bigq(c(0, 0))
    for (ix in split(seq_len(20), block)) {
      r <- rank(e[ix])
      d <- gmp::as.bigq(rowSums(abs(outer(r, r, "-"))), length(ix) - 1)
      r <- gmp::as.bigq(r)
      t <- G[ix, g] == 1
      total[1] <- total[1] + sum((r - sum(r) / length(ix))[t])
      total[2] <- total[2] + sum((d - sum(d) / length(ix))[t])
    }
    as.character(total)
  }, character(2))
  for (refit in c(TRUE, FALSE)) {
    stats <- riposte:::riposte_residual_perm_stats(y, X, block, G, learner, reps, refit)$stats
    if (refit) {
      for (k in 1:2) {
        expect_lt(length(unique(exact[k, ])), ncol(G))        # the sums do tie
        expect_identical(match(stats[, k], stats[, k]), match(exact[k, ], exact[k, ]))
      }
    } else {
      ## the fit on the observed controls gives fixed scores
      e <- y - learner(X, y, G[, 1] == 0)
      P <- riposte:::riposte_exact_pvalues(e, block, G, reps)
      expect_identical(apply(stats, 2, riposte_midp), P)
    }
  }
})
