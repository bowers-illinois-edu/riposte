## test-exact-combinations.R
##
## The statistical content: the p-value of the max, the quadratic, the Cauchy,
## the hybrid, and the min-p (with or without a block statistic) is the share of
## assignments at which the combined statistic is at least as large as at the
## observed one. Two assignments whose statistics are equal in the recorded data
## must count as equal. Two whose statistics differ, however little, must not.
## These are the part B tests of PLAN_exact_ties_2026-12-14.md. They call
## riposte_test() and compare its p-value with one computed from exact fractions
## on the same assignments (helper-exact.R, helper-exact-combine.R). The tests of
## how riposte_test() reads outcomes, clusters, and covariates are in
## test-exact-riposte-test.R.
##
## Three kinds of outcome are used throughout.
##   gift    one gift of $1 billion among gifts of about $50, in dollars and
##           cents. Treated sums can differ by one cent in $500 million.
##   small   outcomes around 1e-7. Through 0.0.0.9017 riposte counted treated
##           sums closer than 1.5e-8 as tied, and here many are closer.
##   tenths  counts divided by 10. Many treated sums are equal in the data and
##           differ in R's arithmetic. 0.0.0.9017 gets most of these right. They
##           are here because deleting its tolerance and doing nothing else
##           would get them wrong.
##
## R computes tan() with rounding, so the expected Cauchy p-values are not exact
## arithmetic. exact_cauchy_p() counts a Cauchy average as equal to the observed
## one when they agree to 1e-11, and stops if any average is too close to the
## observed one to call.

skip_if_not_installed("gmp")

raw_only <- riposte_reps_default()["raw"]

designs <- list(gift = combo_design("gift", 6), small = combo_design("small", 5),
                tenths = combo_design("tenths", 4))
parts <- lapply(designs, exact_parts)

## ---- the max ---------------------------------------------------------------

test_that("the max counts the assignments whose largest standardized sum is at least the observed one", {
  for (nm in names(designs)) {
    for (alt in c("two.sided", "greater", "less")) {
      res <- run_combo(designs[[nm]], statistic = "max", alternative = alt)
      exact <- exact_max(parts[[nm]]$scores, designs[[nm]]$b, parts[[nm]]$G, alt)
      expect_equal(res$p.value, exact$p.value, label = paste(nm, alt, "p-value"))
      expect_equal(res$statistic, exact$statistic, tolerance = 1e-6,
                   label = paste(nm, alt, "statistic"))
    }
  }
})

test_that("one gift of $1 billion does not make every assignment tie with the observed one", {
  ## With the raw outcome alone and one block, every standardized sum is close
  ## to 1 or -1, by which side holds the gift. The remaining gifts order the
  ## assignments within each side.
  d <- combo_design("gift", 2, B = 1L, nb = 16L)
  p <- exact_parts(d)
  raw <- p$scores["raw"]
  for (alt in c("two.sided", "greater", "less")) {
    expect_equal(run_combo(d, statistic = "max", alternative = alt,
                           representations = raw_only)$p.value,
                 exact_max(raw, d$b, p$G, alt)$p.value, label = paste("max", alt))
  }
  expect_equal(run_combo(d, statistic = "quadratic", representations = raw_only)$p.value,
               share_at_least_first(exact_quadratic(raw, d$b, p$G)$q))
  for (rule in c("midp", "randomization", "asymptotic")) {
    expect_equal(run_combo(d, representations = raw_only,
                           minp = riposte_minp_control(pvalue = rule))$p.value,
                 exact_minp_p(exact_member_p(raw, d$b, p$G, rule)),
                 label = paste("min-p,", rule))
  }
})

test_that("on a two-valued outcome every combination is the test of the raw outcome", {
  ## In one block every representation of a two-valued outcome that varies is a
  ## linear function of the outcome. All have the same standardized sum up to
  ## sign, so every two-sided combination orders the assignments alike.
  d <- data.frame(y = rep(c(0.1, 0.3, 0.1, 0.1, 0.3), 4) / 1e8, z = rep(0:1, 10), b = factor(1))
  d$z <- d$z[c(3:20, 2, 1)]
  p <- exact_parts(d)
  raw <- exact_max(p$scores["raw"], d$b, p$G)$p.value
  for (stat in c("max", "minp", "cauchy", "hybrid", "quadratic")) {
    expect_equal(run_combo(d, statistic = stat)$p.value, raw, label = stat)
  }
})

## ---- the Cauchy and the hybrid ------------------------------------------------

test_that("the Cauchy and the hybrid count the assignments whose average is at least the observed one", {
  for (nm in names(designs)) {
    d <- designs[[nm]]
    six <- names(parts[[nm]]$scores)
    P <- exact_member_p(parts[[nm]]$scores, d$b, parts[[nm]]$G)
    cauchy <- run_combo(d, statistic = "cauchy")
    expect_equal(cauchy$p.value, exact_cauchy_p(P[, six])$p.value, label = paste(nm, "Cauchy"))
    expect_equal(cauchy$statistic, exact_cauchy_p(P[, six])$statistic,
                 label = paste(nm, "Cauchy statistic"))
    hybrid <- run_combo(d, statistic = "hybrid")
    expect_equal(hybrid$p.value, exact_cauchy_p(P)$p.value, label = paste(nm, "hybrid"))
    expect_equal(hybrid$component_p, P[1, ], label = paste(nm, "hybrid mid-p values"))
    for (alt in c("greater", "less")) {
      one <- exact_member_p(parts[[nm]]$scores, d$b, parts[[nm]]$G, alternative = alt,
                            quadratic = FALSE)
      expect_equal(run_combo(d, statistic = "cauchy", alternative = alt)$p.value,
                   exact_cauchy_p(one)$p.value, label = paste(nm, "Cauchy", alt))
    }
  }
})

test_that("different mid-p values with the same Cauchy average count as tied", {
  ## Write t(p) for tan((0.5 - p) pi). Then t(0.1) + t(0.6) = 2 t(0.2), because
  ## cot(a) + cot(a + pi / 2) = 2 cot(2a). So two assignments with different mid-p
  ## values can have the same Cauchy average, and R's rounding separates them. A
  ## review of 2026-12-15 found this design by listing all 70 assignments of 4 of
  ## 8 units. Its mid-p values (60, 60, 80) / 140 and (120, 120, 10) / 140 have the
  ## same average. riposte_exact_cauchy(), not yet written, takes the mid-p values
  ## with one row per assignment, the observed one first, and returns a list whose
  ## p.value is the observed assignment's.
  t_of <- function(p) { tan((0.5 - p) * pi) }
  expect_equal(t_of(0.1) + t_of(0.6), 2 * t_of(0.2))
  expect_equal(sum(t_of(c(60, 60, 80) / 140)), sum(t_of(c(120, 120, 10) / 140)))
  y <- c(1, 4, 1, 2, 1, 1, 5, 4)
  one <- factor(rep(1, 8))
  z <- as.numeric(1:8 %in% c(1, 2, 4, 8))
  G <- enumerate_assignments(one)
  G <- G[, order(colSums(G != z))]                      # the observed one first
  s <- exact_scores_all(exact_read15(y), one)[c("mean_dist", "mean_rank_dist", "max_dist")]
  P <- exact_member_p(s, one, G, quadratic = FALSE)
  expect_equal(exact_cauchy_p(P)$p.value, 58 / 70)
  expect_equal(riposte:::riposte_exact_cauchy(P)$p.value, 58 / 70)
  ## the same with an assignment that has the other three mid-p values observed.
  ## If R's rounding separated the averages, one of the two would be wrong.
  other <- which(P[, "max_dist"] * 140 > 79.5 & P[, "max_dist"] * 140 < 80.5 &
                   P[, "mean_dist"] * 140 > 59.5 & P[, "mean_dist"] * 140 < 60.5)[1]
  P2 <- P[c(other, setdiff(seq_len(nrow(P)), other)), ]
  expect_equal(exact_cauchy_p(P2)$p.value, 58 / 70)
  expect_equal(riposte:::riposte_exact_cauchy(P2)$p.value, 58 / 70)
})

## ---- the min-p and the block statistic ------------------------------------------

test_that("the min-p and its p-values are exact under every rule, with and without block statistics", {
  ## Under the "asymptotic" rule each p-value is the normal or chi-square tail of
  ## a statistic. The statistic is exact and is converted to one of R's numbers
  ## before the tail is taken.
  blocks <- c("raw", "rank")
  for (nm in names(designs)) {
    d <- designs[[nm]]
    for (rule in c("midp", "randomization", "asymptotic")) {
      P <- exact_member_p(parts[[nm]]$scores, d$b, parts[[nm]]$G, rule, blocks = blocks)
      observed <- if (rule == "asymptotic") { exp(P[1, ]) } else { P[1, ] }
      with <- run_combo(d, minp = riposte_minp_control(pvalue = rule, block = blocks))
      expect_equal(with$p.value, exact_minp_p(P), label = paste(nm, rule, "with blocks"))
      expect_equal(with$component_p, observed, tolerance = 1e-6,
                   label = paste(nm, rule, "p-values"))
      without <- run_combo(d, minp = riposte_minp_control(pvalue = rule))
      expect_equal(without$p.value, exact_minp_p(P[, !colnames(P) %in% c("block_raw", "block_rank")]),
                   label = paste(nm, rule, "without blocks"))
    }
  }
})

test_that("the one-sided min-p is exact under every rule", {
  for (nm in names(designs)) {
    for (alt in c("greater", "less")) {
      for (rule in c("midp", "randomization", "asymptotic")) {
        P <- exact_member_p(parts[[nm]]$scores, designs[[nm]]$b, parts[[nm]]$G, rule,
                            alternative = alt, quadratic = FALSE)
        res <- run_combo(designs[[nm]], alternative = alt,
                         minp = riposte_minp_control(pvalue = rule))
        expect_equal(res$p.value, exact_minp_p(P), label = paste(nm, alt, rule))
      }
    }
  }
})

## ---- the quadratic, the screen, and riposte_components() ----------------------------

test_that("the quadratic and the screen's version of it are exact", {
  ## Two more designs in tenths: R without a tolerance gets the quadratic wrong in
  ## the first and the screen wrong in the second.
  all_designs <- c(designs, list(tenths_10 = combo_design("tenths", 10),
                                 tenths_3 = combo_design("tenths", 3)))
  for (nm in names(all_designs)) {
    d <- all_designs[[nm]]
    p <- exact_parts(d)
    s <- p$scores
    G <- p$G
    oracle <- exact_quadratic(s, d$b, G)
    res <- run_combo(d, statistic = "quadratic")
    expect_equal(res$p.value, share_at_least_first(oracle$q), label = paste(nm, "quadratic"))
    expect_equal(as.integer(res$df), length(oracle$kept), label = paste(nm, "sums kept"))
    ## the screen shrinks the null covariance toward its diagonal by the share
    ## lambda it reports, which does not depend on the assignment
    scr <- run_combo(d, statistic = "screen")
    a <- gmp::as.bigq(scr$screen$lambda)
    expect_gt(scr$screen$lambda, 0)
    Sigma <- exact_null_cov(s, d$b, G[, 1])
    for (i in seq_along(s)) {
      for (j in setdiff(seq_along(s), i)) { Sigma[i, j] <- Sigma[i, j] * (1 - a) }
    }
    Sinv <- gmp::solve.bigq(Sigma)
    sums <- lapply(s, function(v) { plain(exact_sums(v, G)) })
    q <- gmp::as.bigq(rep(0, ncol(G)))
    for (i in seq_along(s)) {
      for (j in seq_along(s)) { q <- q + sums[[i]] * sums[[j]] * plain(Sinv[i, j]) }
    }
    expect_equal(scr$p.value, share_at_least_first(q), label = paste(nm, "screen"))
  }
})

test_that("riposte_components() reports the exact mid-p values", {
  for (nm in names(designs)) {
    P <- exact_member_p(parts[[nm]]$scores, designs[[nm]]$b, parts[[nm]]$G, quadratic = FALSE)
    res <- riposte_components(y ~ z | b, designs[[nm]], nresample = n_draws, seed = 3)
    expect_equal(res$component_p, P[1, ], label = nm)
  }
})
