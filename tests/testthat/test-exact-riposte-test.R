## test-exact-riposte-test.R
##
## How riposte_test() and riposte_components() use the exact comparisons of
## test-exact-combinations.R: batches of redrawn assignments, cluster means,
## matched-pair representations, the decimal places the user states, and
## covariance adjustment. Under covariance adjustment the outcomes minus the
## learner's predictions are computed in R, so those tests ask that assignments
## with the same data give the same p-value. They do not ask that the p-value
## match an exact one. These are part B tests of PLAN_exact_ties_2026-12-14.md.

skip_if_not_installed("gmp")

## ---- how riposte_test() uses the exact comparisons ---------------------------------

test_that("drawing the assignments in small batches changes no p-value", {
  d <- combo_design("tenths", 4)
  settings <- list(list(statistic = "max"), list(statistic = "cauchy"),
                   list(statistic = "hybrid"),
                   list(minp = riposte_minp_control(block = "rank")),
                   list(adjust = ~ x))
  d$x <- rep(0:1, 8)
  whole <- lapply(settings, function(a) { do.call(run_combo, c(list(d), a))$p.value })
  old <- options(riposte.batch_entries = 16 * 7)         # 7 assignments at a time
  on.exit(options(old))
  batched <- lapply(settings, function(a) { do.call(run_combo, c(list(d), a))$p.value })
  expect_identical(batched, whole)
})

test_that("cluster means are averages of the recorded outcomes", {
  ## Clusters of three have means in thirds, which no decimal of 15 digits equals:
  ## read that way, 1/3 + 1/3 and 2/3 + 0 differ in the last digit. The outcomes of
  ## the units are recorded numbers, so riposte reads those and then averages.
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(1)
  d <- data.frame(b = factor(rep(1:2, each = 24)), cl = rep(1:16, each = 3),
                  y = rpois(48, 1))
  zc <- c(sample(rep(0:1, 4)), sample(rep(0:1, 4)))
  d$z <- zc[d$cl]
  bc <- factor(rep(1:2, each = 8))
  means <- gmp::as.bigq(rowsum(d$y, d$cl)[, 1], 3)
  s <- drop_constant(exact_scores_all(means, bc))
  G <- draws_for_seed(zc, bc, n_draws, 3)
  P <- exact_member_p(s, bc, G)
  ## two-digit labels, so that the clusters sort in the order of zc
  d$cl <- sprintf("%02d", d$cl)
  expect_equal(run_combo(d, clusters = "cl")$p.value, exact_minp_p(P))
  expect_equal(run_combo(d, clusters = "cl", statistic = "hybrid")$p.value,
               exact_cauchy_p(P)$p.value)
  expect_equal(run_combo(d, clusters = "cl", statistic = "max")$p.value,
               exact_max(s, bc, G)$p.value)
})

test_that("a representation of the whole design is compared exactly, as a block's representation is", {
  ## The matched-pair representations take the outcomes of every pair at once,
  ## f(y, block), because they rank the differences across pairs. The outcomes here
  ## are whole numbers, whose differences R computes without rounding. With
  ## decimals R can rank two equal differences apart. This test does not cover that.
  set.seed(4)
  pair <- factor(rep(1:8, each = 2))
  y <- round(10 * rnorm(16))
  G <- riposte_block_draws(rep(c(1, 0), 8), pair, 199)
  reps <- riposte_pair_reps("wilcoxon")
  s <- gmp::as.bigq(reps[[1]](y, pair))
  for (ix in split(seq_along(y), pair)) { s[ix] <- s[ix] - sum(s[ix]) / 2 }
  P <- riposte:::riposte_exact_pvalues(y, pair, G, reps)
  expect_identical(unname(P[, 1]), exact_pvalues(exact_sums(s, G)))
})

## ---- reading the outcomes --------------------------------------------------------

test_that("the user can state the decimal places in riposte_test()", {
  ## post minus pre, each recorded to one decimal place
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(2)
  pre <- round(runif(16, 0, 10), 1)
  post <- round(pre + rpois(16, 2) / 10, 1)
  d <- data.frame(y = post - pre, z = rep(0:1, 8), b = factor(rep(1:2, each = 8)))
  s <- drop_constant(exact_scores_all(exact_decimals(d$y, 1), d$b))
  G <- draws_for_seed(d$z, d$b, n_draws, 3)
  P <- exact_member_p(s, d$b, G)
  res <- run_combo(d, decimals = 1)
  expect_equal(res$p.value, exact_minp_p(P))
  expect_equal(res$component_p, P[1, ])
  expect_output(print(res), "1 decimal place")
  expect_output(print(run_combo(d)), "15 significant digits")
  expect_error(run_combo(d, decimals = -1), "decimals")
  comp <- riposte_components(y ~ z | b, d, nresample = n_draws, seed = 3, decimals = 1)
  expect_equal(comp$component_p, P[1, colnames(P) != "quadratic"])
})

## every statistic, with and without covariance adjustment
all_settings <- function() {
  base <- lapply(c("minp", "max", "cauchy", "hybrid", "quadratic", "screen"),
                 function(s) { list(statistic = s) })
  c(base, lapply(base, function(a) { c(a, list(adjust = ~ x)) }),
    lapply(base, function(a) { c(a, list(adjust = ~ x, adjust_refit = FALSE)) }))
}

discrete_design <- function(seed = 12) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  data.frame(y = (3 + rpois(16, 2)) / 10, x = rep(0:1, 8),
             z = c(sample(rep(0:1, 4)), sample(rep(0:1, 4))),
             b = factor(rep(1:2, each = 8)))
}

test_that("outcomes recorded as the same decimal give the same p-value however R stores them", {
  ## (0.3 + 0.1) - 0.1 is stored as 0.30000000000000004, and 0.3 is not
  d <- discrete_design()
  e <- d
  odd <- seq(1, 16, by = 2)
  e$y[odd] <- (d$y[odd] + 0.1) - 0.1
  stopifnot(any(e$y != d$y), all(exact_read15(e$y) == exact_read15(d$y)))
  for (a in all_settings()) {
    expect_identical(do.call(run_combo, c(list(e), a))$p.value,
                     do.call(run_combo, c(list(d), a))$p.value,
                     label = paste(names(a), sapply(a, format), collapse = " "))
  }
})

test_that("treating one of two identical units or the other gives the same p-value", {
  ## Two units in one block with the same outcome and the same covariate are
  ## interchangeable: the treated and control groups hold the same data whichever
  ## of the two is treated. With one seed the redrawn assignments are the same for
  ## both, so the p-values must be identical, with covariance adjustment too.
  ## Without a tie rule, R's rounding can separate the two under adjustment.
  ## In these two designs it does so for most of the statistics.
  for (seed in c(10, 22)) {
    d <- discrete_design(seed)
    swaps <- subset(expand.grid(i = which(d$z == 1), j = which(d$z == 0)),
                    d$b[i] == d$b[j] & d$y[i] == d$y[j] & d$x[i] == d$x[j])
    stopifnot(nrow(swaps) >= 2)
    for (a in all_settings()) {
      base <- do.call(run_combo, c(list(d), a))$p.value
      for (r in seq_len(nrow(swaps))) {
        e <- d
        e$z[c(swaps$i[r], swaps$j[r])] <- c(0, 1)
        expect_identical(do.call(run_combo, c(list(e), a))$p.value, base,
                         label = paste(seed, paste(names(a), sapply(a, format), collapse = " ")))
      }
    }
  }
})

test_that("under the sharp null hypothesis no statistic rejects more often than its level", {
  ## The outcomes are fixed, and each of the 70 assignments of 4 of 8 units is the
  ## observed one equally often, as the sharp null hypothesis implies. The outcomes
  ## tie often, so many assignments share a value of each statistic. Four sets of
  ## 99 redrawn assignments per observed one give 280 tests per statistic.
  skip_on_cran()
  one <- factor(rep(1, 8))
  G <- enumerate_assignments(one)
  settings <- c(lapply(c("minp", "max", "cauchy", "hybrid", "quadratic"),
                       function(s) { list(statistic = s) }),
                lapply(c("minp", "max", "cauchy"),
                       function(s) { list(statistic = s, alternative = "greater") }),
                lapply(c("cauchy", "hybrid"),
                       function(s) { list(statistic = s, adjust = ~ x) }))
  d <- data.frame(y = c(1, 4, 1, 2, 1, 1, 5, 4) / 10, x = rep(0:1, 4), b = one)
  for (a in settings) {
    p <- vapply(seq_len(280), function(i) {
      d$z <- G[, (i - 1) %% 70 + 1]
      do.call(riposte_test, c(list(y ~ z | b, d, nresample = 99, seed = i), a))$p.value
    }, numeric(1))
    for (alpha in c(0.05, 0.2)) {
      expect_lte(mean(p <= alpha), alpha + 3 * sqrt(alpha * (1 - alpha) / 280),
                 label = paste(paste(names(a), sapply(a, format), collapse = " "), alpha))
    }
  }
})
