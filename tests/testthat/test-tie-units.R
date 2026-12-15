## test-tie-units.R
##
## The statistical content: riposte's p-values must not depend on the units in
## which Y is recorded. Each default representation is either unchanged by a
## change of units (ranks, Huber's psi) or multiplied by it (raw values,
## distances), so the order of the treated sums across assignments, and with it
## every randomization p-value, is the same in any units.
##
## Through 0.0.0.9017 riposte counted two values as tied when they differed by
## less than 1.5e-8 times the larger of 1 and the value. Treated sums recorded
## in small units fell below the 1, and riposte counted sums that differ as
## tied: with y multiplied by 2^-20, 53 of 100 min-p p-values changed
## (MEMO_rounding_checks_2026-12-14.md). Jake decided on 2026-12-14 that riposte
## compare sums exactly instead, following our CMRSS fork of RIQITE
## (PLAN_exact_ties_2026-12-14.md, test-exact-ties.R). riposte_midp() and
## riposte_randp() then compare the numbers they are given as R stores them,
## and the exact sums reach them already ordered.
##
## Multiplying by a power of 2 changes no digit that R stores, so the tests
## that rescale by powers of 2 demand identical p-values. Other factors change
## what R stores, so the test with factors such as 2.54 compares riposte with
## an exact answer computed in whole numbers.
##
## The rule must also treat every assignment alike, because the level of the
## min-p rests on the observed assignment being exchangeable with the redrawn
## ones. Two tests check that directly: reordering the values reorders the
## mid-p values and changes nothing else, and over every assignment of a small
## design the min-p rejects at level alpha no more than a share alpha of the
## time.

test_that("mid-p and randomization p-values do not depend on the units of the values", {
  ## two values that differ by one part in ten thousand, among others
  v <- c(3, 3.0003, -1, 2, 0.5, -2.5)
  for (k in c(-40, -30, -20, 20, 40)) {
    for (alt in c("two.sided", "greater", "less")) {
      expect_identical(riposte_midp(v * 2^k, alt), riposte_midp(v, alt))
      expect_identical(riposte:::riposte_randp(v * 2^k, alt),
                       riposte:::riposte_randp(v, alt))
    }
  }
})

test_that("values that differ by one part in a million are not tied, in any units", {
  v <- c(1, 1 + 1e-6, 5, -3)
  for (k in c(-40, 0, 40)) {
    p <- riposte_midp(v * 2^k, "greater")
    expect_lt(p[2], p[1])
  }
})

test_that("mid-p values equal an exact count in whole numbers, in units that add rounding", {
  ## Poisson outcomes tie, so many treated sums are equal in the data, and some
  ## are exactly at their null mean. Six times the treated sum minus its null
  ## mean is a whole number, so the exact mid-p values come from whole-number
  ## comparisons. Multiplying y by 2.54 or 0.001 changes what R stores and adds
  ## rounding to the sums. The recorded decimals do not change, so neither may
  ## the mid-p values.
  skip_if_not_installed("gmp")
  set.seed(7)
  block <- factor(rep(1:2, each = 6))
  y <- rpois(12, 2)
  G <- enumerate_assignments(block)                     # 400 assignments
  a <- abs(6 * drop(crossprod(G, y)) - 3 * sum(y))
  exact <- (vapply(a, function(x) { sum(a > x) }, numeric(1)) +
              0.5 * vapply(a, function(x) { sum(a == x) }, numeric(1))) / length(a)
  for (k in c(1e-3, 1, 2.54, 1e3, 1e7)) {
    P <- riposte:::riposte_exact_pvalues(y * k, block, G,
                                         list(raw = riposte_reps_default()$raw))
    expect_identical(P[, "raw"], exact,
                     label = sprintf("mid-p of the raw sums with y times %g", k))
  }
})

test_that("the tie rule treats every assignment alike", {
  ## Reordering the values must reorder their mid-p and randomization p-values
  ## and change nothing else; otherwise which row holds the observed assignment
  ## would change the p-values and the observed row would not be exchangeable
  ## with the others.
  set.seed(11)
  v <- c(0.1 + 0.2, 0.3, 0.3, 1, -1, 0.7, 0.7, 2, 0, 0) * 1e6 / 3
  for (i in 1:20) {
    o <- sample(length(v))
    for (alt in c("two.sided", "greater", "less")) {
      expect_identical(riposte_midp(v[o], alt), riposte_midp(v, alt)[o])
      expect_identical(riposte:::riposte_randp(v[o], alt),
                       riposte:::riposte_randp(v, alt)[o])
    }
  }
})

test_that("over every assignment the min-p rejects at alpha no more than a share alpha", {
  ## Each of the 400 assignments of a small blocked design takes a turn as the
  ## observed one, with all 400 as its reference. Under the sharp null
  ## hypothesis every assignment is equally likely, so the share of assignments
  ## whose min-p p-value is at most alpha is the chance of rejecting at alpha.
  ## That share must be at most alpha in any units of Y.
  set.seed(7)
  block <- factor(rep(1:2, each = 6))
  y <- rpois(12, 2)
  G <- enumerate_assignments(block)
  for (k in c(1, 1e-9, 2.54)) {
    sm <- riposte_score_matrix(y * k, block)
    mom <- riposte_sw_moments(sm$scores, G[, 1], block)
    Tm <- crossprod(G, sm$scores)
    for (rule in c("midp", "randomization")) {
      p <- vapply(seq_len(ncol(G)), function(g) {
        rows <- c(g, setdiff(seq_len(ncol(G)), g))
        riposte:::riposte_minp_from_T(Tm[rows, , drop = FALSE], "two.sided", rule,
                                      TRUE, mom$mu, mom$Sigma)$p.value
      }, numeric(1))
      for (alpha in c(0.05, 0.10, 0.20)) {
        expect_lte(mean(p <= alpha), alpha,
                   label = sprintf("share rejected at %.2f, rule %s, y times %g",
                                   alpha, rule, k))
      }
    }
  }
})

test_that("a single value has mid-p 0.5", {
  ## riposte_midp() is exported; the SD of one value is NA in R
  expect_identical(riposte_midp(3), 0.5)
  expect_identical(riposte:::riposte_randp(3), 1)
})

test_that("riposte_test() gives the same p-value whatever the units of the outcome", {
  ## Every path that computes mid-p or randomization p-values from treated sums:
  ## the two-sided and one-sided min-p, the min-p with a block statistic, the
  ## Cauchy combination and the hybrid, covariance adjustment, a cluster design,
  ## and riposte_components().
  set.seed(20261214)
  d <- data.frame(block = factor(rep(1:4, each = 10)), y = rpois(40, 3),
                  x = rnorm(40), cluster = rep(1:20, each = 2))
  d$z <- unlist(lapply(1:4, function(b) { sample(rep(0:1, 5)) }))
  ## a cluster design assigns treatment by cluster: two units per cluster
  d$zc <- rep(unlist(lapply(1:4, function(b) { sample(rep(0:1, length.out = 5)) })),
              each = 2)
  run <- function(yname, s) {
    f <- stats::as.formula(paste(yname, if (isTRUE(s$cluster)) "~ zc | block" else "~ z | block"))
    args <- list(formula = f, data = d, nresample = 499, seed = 3)
    if (isTRUE(s$components)) {
      return(do.call(riposte_components, args)$component_p)
    }
    if (isTRUE(s$cluster)) { args$clusters <- "cluster" }
    args <- c(args, s$args)
    do.call(riposte_test, args)$p.value
  }
  settings <- list(
    list(label = "min-p, mid-p values", args = list(statistic = "minp")),
    list(label = "min-p, randomization p-values",
         args = list(statistic = "minp", minp = riposte_minp_control(pvalue = "randomization"))),
    list(label = "one-sided min-p", args = list(statistic = "minp", alternative = "less")),
    list(label = "min-p with the rank block statistic",
         args = list(statistic = "minp", minp = riposte_minp_control(block = "rank"))),
    list(label = "Cauchy", args = list(statistic = "cauchy")),
    list(label = "hybrid", args = list(statistic = "hybrid")),
    list(label = "min-p with covariance adjustment", args = list(statistic = "minp", adjust = ~ x)),
    list(label = "min-p in a cluster design", args = list(statistic = "minp"), cluster = TRUE),
    list(label = "riposte_components()", components = TRUE)
  )
  for (s in settings) {
    base <- run("y", s)
    ## a change of units multiplies the recorded values by a decimal
    for (k in c(1e-6, 2.54, 1e6)) {
      d$ys <- d$y * k
      expect_identical(run("ys", s), base,
                       label = sprintf("%s with y times %g", s$label, k))
    }
  }
})
