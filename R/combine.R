## combine.R --- the three combinations.
##
## THE POINT. From the representation linear statistics, riposte forms three
## combinations, all referred to the randomization distribution:
##   quadratic  (T - mu)' Sigma^+ (T - mu) using the FULL permutation covariance
##              (closed-form mu, Sigma; Moore-Penrose inverse of the correlation
##              matrix, riposte_std_pinv()).
##              The STATISTIC uses the exact closed-form moments (not estimated
##              from the draws, which made the proposal's version anti-conservative
##              by O(1/nresample)); its P-VALUE is the share of the randomization
##              distribution at least as large as observed. Pools overlapping
##              evidence.
##   cauchy     mean of the pole-aware Cauchy transform of the representations'
##              two-sided MID-P permutation p-values; uses only marginal
##              calibration, ignores the covariance. Mid-p keeps the transform off
##              its poles --- no clamp, no probit.
##   max        the largest standardized representation; a third comparison.
##   minp       the smallest of several p-values (single-step min-p): the
##              representations' and, by default, the quadratic's. Its rules for
##              computing those p-values are in minp.R.
##   hybrid     the Cauchy average of the representations' two-sided mid-p
##              values and the quadratic's mid-p value, seven terms with equal
##              weight for the default six representations.
##
## The Cauchy, the max, and min-p also take a one-sided alternative. "greater" counts
## only treated-score sums above their permutation mean, "less" only sums below
## it: the Cauchy averages the transforms of one-sided mid-p values, and the max
## takes the largest standardized sum in the named direction. The quadratic
## squares every departure, so it has no one-sided form. With scores that rise
## with the outcome, "less" asks whether treated outcomes are lower (harm).
##
## All of them can read the same draws, so they are compared on one
## randomization distribution. Only the references are Monte-Carlo; the
## quadratic's moments and the max's scales are closed-form.
##
## TWO SETS OF FUNCTIONS. Without covariance adjustment the scores are fixed, and
## riposte_quadratic(), riposte_cauchy(), riposte_max(), and riposte_hybrid()
## compare assignments exactly (exact-sums.R, exact-quadratic.R,
## exact-combine.R). With it the scores change at every assignment and R computes
## them with rounding. The functions ending in _from_T then work on the treated
## sums as R stores them. Neither set uses a tie tolerance. Under adjustment two
## assignments that treat units with the same outcomes and covariates get the
## same sums because riposte computes both from the same assignment (adjust.R).

`%||%` <- function(a, b) if (is.null(a)) b else a

## ---- combinations on a statistics matrix ------------------------------------
## Tmat is (1 + nresample) x representations, row 1 the observed assignment. The
## adjusted path builds it from per-permutation residuals and supplies
## Monte-Carlo moments.

## The quadratic form at every row of Tmat, with riposte_std_pinv()'s inverse.
## The columns are combined one pair at a time because a matrix product can
## round two equal rows differently, and equal rows must give equal values.
riposte_q_from_T <- function(Tmat, mu, inv) {
  cen <- sweep(sweep(Tmat, 2, mu), 2, inv$sd, "/")
  q <- numeric(nrow(cen))
  for (a in seq_len(ncol(cen))) {
    for (b in seq_len(ncol(cen))) { q <- q + cen[, a] * inv$R_pinv[a, b] * cen[, b] }
  }
  q
}

riposte_quadratic_from_T <- function(Tmat, mu, Sigma) {
  ## invert the correlation matrix of the score sums, not their covariance
  ## (issue #1): in exact arithmetic Q is the same either way, but the rank sum's
  ## variance can be 10^7 times the raw sum's, and a cutoff relative to the
  ## largest eigenvalue of Sigma then drops real directions and makes Q depend
  ## on the units of Y
  inv <- riposte_std_pinv(Sigma)
  q <- riposte_q_from_T(Tmat, mu, inv)
  list(statistic = unname(q[1]), p.value = riposte_perm_pvalue(q), df = inv$rank)
}

riposte_cauchy_from_T <- function(Tmat, alternative = "two.sided", mu = NULL) {
  ## departures from the null mean: zero without adjustment, the pooled mean of
  ## the refit residual sums with it (Jake's decision of 2026-11-16)
  if (!is.null(mu)) Tmat <- sweep(Tmat, 2, mu)
  ## mid-p of each rep at each assignment, in the requested direction
  P <- apply(Tmat, 2, riposte_midp, alternative = alternative)
  avg <- riposte_exact_cauchy(P)
  list(statistic = avg$statistic, p.value = avg$p.value,
       component_midp = stats::setNames(P[1, ], colnames(Tmat)))
}

riposte_hybrid_from_T <- function(Tmat, mu, Sigma) {
  ## The Hybrid referred to the randomization distribution: at every
  ## assignment, the Cauchy terms of the representations' two-sided mid-p values
  ## and of the quadratic's mid-p value (large Q is extreme), averaged with equal
  ## weight. Mid-p values stay strictly inside (0, 1), so a representation whose
  ## treated sum sits at its mean contributes a finite term instead of minus
  ## infinity. The quadratic uses the same correlation-scale inverse as
  ## riposte_quadratic_from_T().
  inv <- riposte_std_pinv(Sigma)
  q <- riposte_q_from_T(Tmat, mu, inv)
  P <- cbind(apply(sweep(Tmat, 2, mu), 2, riposte_midp, alternative = "two.sided"),
             quadratic = riposte_midp(q, alternative = "greater"))
  avg <- riposte_exact_cauchy(P)
  list(statistic = avg$statistic, p.value = avg$p.value, df = inv$rank,
       component_p = stats::setNames(P[1, ], colnames(P)))
}

riposte_max_from_T <- function(Tmat, mu, sdv, alternative = "two.sided") {
  sdv[sdv == 0] <- 1
  Z <- sweep(sweep(Tmat, 2, mu), 2, sdv, "/")
  ## orient so that a large value is evidence in the requested direction; for
  ## "less" the statistic is the largest standardized shortfall
  Zdir <- switch(alternative, two.sided = abs(Z), greater = Z, less = -Z)
  mx <- apply(Zdir, 1, max)
  list(statistic = unname(mx[1]), p.value = riposte_perm_pvalue(mx),
       which = colnames(Tmat)[which.max(Zdir[1, ])])
}

## ---- combinations compared exactly --------------------------------------------

## Scores as a named list of exact, within-block-centred scores. riposte_test()
## passes the exact scores of exact-scores.R. A numeric matrix, as
## riposte_score_matrix() returns, is taken as R stores it and centred again
## exactly. Scores that R rounded, such as thirds, can then split ties that are
## equal on paper.
riposte_as_exact_scores <- function(scores, block) {
  if (is.list(scores)) { return(scores) }
  scores <- as.matrix(scores)
  blocks <- split(seq_len(nrow(scores)), block)
  out <- lapply(seq_len(ncol(scores)), function(k) {
    s <- gmp::as.bigq(scores[, k])
    for (ix in blocks) { s[ix] <- s[ix] - sum(s[ix]) / length(ix) }
    s
  })
  stats::setNames(out, colnames(scores))
}

#' Quadratic (energy/distance) omnibus
#'
#' @param scores exact centred scores, one named list element per
#'   representation, or a matrix of within-block-centred scores
#'   (riposte_as_exact_scores()).
#' @param z 0/1 treatment vector.
#' @param block block factor.
#' @param draws optional precomputed [riposte_block_draws()] matrix (shared).
#' @param nresample re-randomizations, used only when `draws` is `NULL`.
#' @param lambda the share by which the screen shrinks the null covariance toward
#'   its diagonal; 0 for the quadratic itself.
#' @param Sigma the scores' exact null covariance, computed when `NULL`.
#' @return a list with the observed `statistic`, its permutation `p.value`, and
#'   `df` (the number of treated sums that enter, the degrees of freedom of the
#'   quadratic form).
#' @keywords internal
#' @noRd
riposte_quadratic <- function(scores, z, block, draws = NULL, nresample = 1999L,
                              lambda = 0, Sigma = NULL) {
  scores <- riposte_as_exact_scores(scores, block)
  if (length(scores) == 0L) { return(list(statistic = NA_real_, p.value = NA_real_, df = 0L)) }
  sums <- riposte_exact_design_sums(scores, z, block, nresample, draws)$sums
  if (is.null(Sigma)) { Sigma <- riposte_exact_cov(scores, block, z) }
  q <- riposte_exact_q(sums, Sigma, lambda)
  list(statistic = riposte_exact_double(q$num[1L], q$den),
       p.value = riposte_exact_upper_p(q$num), df = length(q$kept))
}

#' Cauchy (ACAT) combination of the representations' mid-p permutation p-values
#'
#' @inheritParams riposte_quadratic
#' @param alternative `"two.sided"`, `"greater"`, or `"less"`: the direction of
#'   the mid-p values that are combined.
#' @return a list with the observed `statistic`, its permutation `p.value`, and
#'   `component_midp` (each representation's observed mid-p value).
#' @keywords internal
#' @noRd
riposte_cauchy <- function(scores, z, block, draws = NULL, nresample = 1999L,
                           alternative = "two.sided") {
  scores <- riposte_as_exact_scores(scores, block)
  if (length(scores) == 0L) {
    return(list(statistic = NA_real_, p.value = NA_real_, component_midp = numeric(0)))
  }
  P <- riposte_exact_sum_p(riposte_exact_design_sums(scores, z, block, nresample, draws)$sums,
                           alternative)
  c(riposte_exact_cauchy(P), list(component_midp = stats::setNames(P[1L, ], names(scores))))
}

#' Hybrid combination (six representations and the quadratic, Cauchy-combined)
#'
#' @inheritParams riposte_quadratic
#' @return a list with the observed `statistic`, its permutation `p.value`,
#'   `df` (the quadratic's degrees of freedom), and `component_p` (the seven
#'   observed mid-p values).
#' @keywords internal
#' @noRd
riposte_hybrid <- function(scores, z, block, draws = NULL, nresample = 1999L,
                           Sigma = NULL) {
  scores <- riposte_as_exact_scores(scores, block)
  sums <- riposte_exact_design_sums(scores, z, block, nresample, draws)$sums
  if (is.null(Sigma)) { Sigma <- riposte_exact_cov(scores, block, z) }
  q <- riposte_exact_q(sums, Sigma)
  P <- cbind(riposte_exact_sum_p(sums), quadratic = riposte_exact_p(q$num, "midp"))
  c(riposte_exact_cauchy(P),
    list(df = length(q$kept),
         component_p = stats::setNames(P[1L, ], c(names(scores), "quadratic"))))
}

#' Max combination (largest standardized representation)
#'
#' @inheritParams riposte_quadratic
#' @param alternative `"two.sided"` (largest absolute standardized sum),
#'   `"greater"` (largest), or `"less"` (largest in the negative direction).
#' @return a list with the observed `statistic`, its permutation `p.value`, and
#'   `which` (the representation attaining the observed maximum).
#' @keywords internal
#' @noRd
riposte_max <- function(scores, z, block, draws = NULL, nresample = 1999L,
                        alternative = "two.sided", Sigma = NULL) {
  scores <- riposte_as_exact_scores(scores, block)
  if (length(scores) == 0L) {
    return(list(statistic = NA_real_, p.value = NA_real_, which = NA_character_))
  }
  sums <- riposte_exact_design_sums(scores, z, block, nresample, draws)$sums
  if (is.null(Sigma)) { Sigma <- riposte_exact_cov(scores, block, z) }
  riposte_exact_max(sums, Sigma, alternative)
}
