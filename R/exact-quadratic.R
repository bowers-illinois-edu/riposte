## exact-quadratic.R --- the quadratic combination in exact arithmetic.
##
## THE POINT. The quadratic combination is c' Sigma^-1 c, with c the treated
## sums minus their null means and Sigma their null covariance (the paper's
## formula). Two assignments with different sums can have the same value, and
## R's rounding then makes the two unequal: a review on 2026-12-14 found R's
## quadratic p-value up to 0.39 from the exact one with Poisson outcomes once
## no tolerance was used. So riposte computes the value exactly at every
## assignment.
##
## WHICH SUMS. Sigma can be singular or nearly so: in matched pairs the Huber
## sum is a fixed multiple of the rank sum. Through 0.0.0.9017 riposte, like
## the paper's code, inverted Sigma on the eigenvectors of its correlation
## matrix whose eigenvalue exceeded sqrt(machine epsilon) times the largest.
## R computes eigenvalues with rounding, so that statistic has no exact value.
## Jake's rule of 2026-12-14 keeps the paper's formula and replaces the cutoff:
## take the sums in the order the representations are listed, and keep a sum
## only if the share of its null variance not explained by the sums already
## kept, 1 - R^2 computed exactly, exceeds 2^-26 (about 1.5e-8, the size of the
## old cutoff). The review measured values within 8e-8 of the old ones. The
## value depends slightly on the order of the representations, which is why the
## order is fixed.

## exact Strasser-Weber null covariance of the treated sums of centred scores.
##
## Adding fractions one at a time reduces each partial sum to lowest terms, which
## took most of the time with 100,000 units. So each block's scores go over one
## denominator, and the products added within a block are whole numbers.
riposte_exact_cov <- function(scores, block, z) {
  K <- length(scores)
  b_of <- match(block, unique(block))
  n_b <- tabulate(b_of)
  m_b <- as.numeric(rowsum(as.numeric(z), b_of, reorder = TRUE))
  used <- which(n_b > 1L & m_b > 0 & m_b < n_b)
  Sigma <- gmp::matrix.bigq(gmp::as.bigq(rep(0, K * K)), K, K)
  if (length(used) == 0L) { return(Sigma) }
  w <- gmp::as.bigq(m_b * (n_b - m_b), n_b * pmax(1, n_b - 1))
  over_blocks <- lapply(scores, function(s) {
    d <- as.character(gmp::denominator(s))
    den <- do.call(c, lapply(unname(split(d, b_of)), function(x) {
      riposte_exact_lcm(gmp::as.bigz(unique(x)))
    }))
    list(den = den, num = gmp::numerator(s * den[b_of]))
  })
  for (a in seq_len(K)) {
    for (b in seq_len(a)) {
      p <- riposte_exact_split(over_blocks[[a]]$num * over_blocks[[b]]$num)
      ## rowsum() adds whole numbers below 2^26, so each block's total is exact
      total <- riposte_exact_assemble(rowsum(p, b_of, reorder = TRUE), NULL)$num
      add <- sum((w * gmp::as.bigq(total, over_blocks[[a]]$den * over_blocks[[b]]$den))[used])
      Sigma[a, b] <- add
      Sigma[b, a] <- add
    }
  }
  Sigma
}

## the positions of the sums kept by the rule above
riposte_exact_keep <- function(Sigma) {
  floor_share <- gmp::as.bigq(1, gmp::as.bigz(2)^26)
  kept <- integer(0)
  for (j in seq_len(nrow(Sigma))) {
    if (Sigma[j, j] == 0) { next }
    if (length(kept) == 0L) { kept <- j; next }
    cross <- gmp::matrix.bigq(Sigma[kept, j], length(kept), 1L)
    coef <- gmp::solve.bigq(Sigma[kept, kept], cross)
    unexplained <- 1 - sum(cross[, 1L] * coef[, 1L]) / Sigma[j, j]
    if (unexplained > floor_share) { kept <- c(kept, j) }
  }
  kept
}

#' The quadratic form of exact treated sums
#'
#' @param sums list of `riposte_exact_sums()` results, one per representation.
#' @param Sigma their exact null covariance.
#' @param lambda the share by which the screen shrinks `Sigma` toward its
#'   diagonal: each covariance is multiplied by 1 - lambda. The number R stores
#'   is taken as exact. It depends on the outcomes and the design and not on the
#'   assignment, so the test keeps its level.
#' @return a list with `num` (a `bigz` vector) and `den`: the value at assignment
#'   g is `num[g] / den`; and `kept`, the positions of the sums that enter.
#' @keywords internal
#' @noRd
riposte_exact_q <- function(sums, Sigma, lambda = 0) {
  if (lambda > 0) {
    share <- 1 - gmp::as.bigq(lambda)
    for (a in seq_along(sums)) {
      for (b in setdiff(seq_along(sums), a)) { Sigma[a, b] <- Sigma[a, b] * share }
    }
  }
  kept <- riposte_exact_keep(Sigma)
  if (length(kept) == 0L) {
    stop("no representation's treated sum varies under the design.", call. = FALSE)
  }
  Sinv <- gmp::solve.bigq(Sigma[kept, kept])
  sums <- sums[kept]
  ## q = sum over a, b of num_a num_b Sinv[a, b] / (den_a den_b). Put the
  ## weights Sinv[a, b] / (den_a den_b) over one denominator, so that q times
  ## that denominator is a whole number at every assignment and orders q.
  weight <- function(a, b) { Sinv[a, b] / gmp::as.bigq(sums[[a]]$den * sums[[b]]$den) }
  pairs <- expand.grid(a = seq_along(kept), b = seq_along(kept))
  weights <- lapply(seq_len(nrow(pairs)), function(i) { weight(pairs$a[i], pairs$b[i]) })
  den <- riposte_exact_lcm(do.call(c, lapply(weights, gmp::denominator)))
  qnum <- gmp::as.bigz(rep(0, length(sums[[1L]]$num)))
  for (i in seq_len(nrow(pairs))) {
    qnum <- qnum + sums[[pairs$a[i]]]$num * sums[[pairs$b[i]]]$num *
      gmp::numerator(weights[[i]] * den)
  }
  list(num = qnum, den = den, kept = kept)
}

#' The quadratic combination, exactly, at every assignment
#'
#' @inheritParams riposte_exact_pvalues
#' @return a list with `kept` (the names of the representations whose sums
#'   enter), `midp` and `randp` (the mid-p and randomization p-value of the
#'   quadratic at each assignment, large values extreme), `statistic` (the
#'   observed value, as the nearest number R stores), and `df` (the number of
#'   sums kept).
#' @keywords internal
#' @noRd
riposte_exact_quadratic <- function(y, block, draws, representations = riposte_reps_default(),
                                    decimals = NULL) {
  yq <- riposte_exact_outcomes(y, decimals)$value
  scores <- riposte_exact_scores(yq, as.numeric(y), block, representations)
  Sigma <- riposte_exact_cov(scores, block, draws[, 1L])
  q <- riposte_exact_q(lapply(scores, riposte_exact_sums, draws = draws), Sigma)
  list(kept = names(representations)[q$kept],
       midp = riposte_exact_p(q$num, "midp"),
       randp = riposte_exact_p(q$num, "randomization"),
       statistic = as.numeric(gmp::as.bigq(q$num[1L], q$den)),
       df = length(q$kept))
}
