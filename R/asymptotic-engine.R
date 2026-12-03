## Large-sample calculations for fixed, unadjusted outcome representations.
## The assignment design still determines the exact mean and covariance of
## the treated-score sums. Only the reference used for the p-value changes.

## Log of the chi-square-1 lower tail, P(chi2_1 < x). Myla Burton reported
## platform-dependent results from pchisq() at extreme small x. Below `tol`
## we use P(chi2_1 < x) = P(|Z| < sqrt(x)) = sqrt(2x/pi) * (1 - x/6 + ...),
## dropping the factor (1 - x/6), which equals 1 in double precision there.
## This needs only log(), so it gives the same answer on every platform.
riposte_log_chisq1_lower <- function(x, tol = 1e-30) {
  small <- x < tol
  out <- numeric(length(x))
  out[small] <- 0.5 * log(2 / pi) + 0.5 * log(x[small])
  out[!small] <- stats::pchisq(x[!small], df = 1, lower.tail = TRUE,
                               log.p = TRUE)
  out
}

riposte_test_asymptotic <- function(des, sm, statistic, alternative = "two.sided",
                                    truncation = 0.9, cap = NULL, minp_quadratic = TRUE,
                                    block_scores = NULL, nresample = 1999L) {
  moments <- riposte_sw_moments(sm$scores, des$z, des$block)
  riposte_assert_testable(moments$Sigma)

  ## A score can vary only in a block with no randomized treatment. It then
  ## has zero randomization variance even though its score column is nonzero.
  ## Such scores cannot be standardized and add no evidence to either test.
  keep <- diag(moments$Sigma) > 0
  dropped <- c(sm$dropped, sm$kept[!keep])
  scores <- sm$scores[, keep, drop = FALSE]
  moments$mu <- moments$mu[keep]
  moments$Sigma <- moments$Sigma[keep, keep, drop = FALSE]
  centered <- as.numeric(crossprod(des$z, scores)) - moments$mu

  ## The quadratic: needed alone and as the hybrid's seventh p-value. The same
  ## inverse as the permutation quadratic (riposte_std_pinv): the correlation
  ## scale keeps the retained directions, and so both the statistic and its
  ## degrees of freedom, free of the units of Y (issue #1). Duplicated scores
  ## add neither.
  quadratic <- function() {
    inv <- riposte_std_pinv(moments$Sigma)
    standardized_c <- centered / inv$sd
    q <- drop(crossprod(standardized_c, inv$R_pinv %*% standardized_c))
    return(list(statistic = q, df = inv$rank,
                log_p = stats::pchisq(q, df = inv$rank, lower.tail = FALSE, log.p = TRUE),
                log_1mp = stats::pchisq(q, df = inv$rank, lower.tail = TRUE, log.p = TRUE)))
  }

  ## Each representation's own p-value. Calculate both tails directly:
  ## subtraction from 1 would erase a small tail, turning a finite Cauchy term
  ## into an artificial infinity. A one-sided p-value is a normal tail of the
  ## standardized sum; the two-sided one is the chi-square tail of its square.
  components <- function() {
    standardized <- centered / sqrt(diag(moments$Sigma))
    if (alternative == "two.sided") {
      squared <- standardized^2
      return(list(log_p = stats::pchisq(squared, df = 1, lower.tail = FALSE, log.p = TRUE),
                  log_1mp = riposte_log_chisq1_lower(squared)))
    }
    oriented <- if (alternative == "greater") standardized else -standardized
    return(list(log_p = stats::pnorm(oriented, lower.tail = FALSE, log.p = TRUE),
                log_1mp = stats::pnorm(oriented, lower.tail = TRUE, log.p = TRUE)))
  }

  ## The Cauchy combination of a set of p-values: Gui, Jiang, and Wang's
  ## truncated conversion when truncation < 1 (see truncated-cauchy.R), Liu and
  ## Xie's untruncated one when truncation = 1.
  ## With `cap`, the paper's rule instead: every p-value above the cap enters as
  ## the cap, then Liu and Xie's combination (riposte_capped_cauchy()).
  combine <- function(log_p, log_1mp) {
    if (!is.null(cap)) {
      capped <- riposte_cap_log_tails(log_p, log_1mp, cap)
      return(riposte_cauchy_log_tails(capped$log_p, capped$log_1mp))
    }
    if (truncation < 1) riposte_truncated_cauchy_log(log_p, truncation)
    else riposte_cauchy_log_tails(log_p, log_1mp)
  }

  if (statistic == "minp") {
    result <- riposte_minp_normal(scores, des$z, des$block, alternative, minp_quadratic,
                                  block_scores, nresample)
  } else if (statistic == "quadratic") {
    qd <- quadratic()
    result <- list(statistic = qd$statistic, p.value = exp(qd$log_p), df = qd$df)
  } else if (statistic == "max") {
    ## the largest standardized sum in the requested direction, referred to the
    ## joint normal distribution of the standardized sums (Rosenbaum 2012)
    standardized <- centered / sqrt(diag(moments$Sigma))
    directed <- switch(alternative, two.sided = abs(standardized),
                       greater = standardized, less = -standardized)
    largest <- max(directed)
    result <- list(statistic = largest,
                   p.value = riposte_max_normal_p(largest, stats::cov2cor(moments$Sigma),
                                                  alternative),
                   df = NA_integer_, which = colnames(scores)[which.max(directed)])
  } else if (statistic == "cauchy") {
    cp <- components()
    result <- combine(cp$log_p, cp$log_1mp)
    result$df <- NA_integer_
    result$component_p <- stats::setNames(exp(cp$log_p), colnames(scores))
  } else {
    ## the hybrid: the six representations' p-values and the quadratic's, with
    ## equal weight
    cp <- components(); qd <- quadratic()
    result <- combine(c(cp$log_p, qd$log_p), c(cp$log_1mp, qd$log_1mp))
    result$df <- qd$df
    result$component_p <- stats::setNames(exp(c(cp$log_p, qd$log_p)),
                                          c(colnames(scores), "quadratic"))
  }

  return(c(result, list(combination = statistic,
                        condition = riposte_screen(moments$Sigma)$condition,
                        screen = NULL, kept = colnames(scores),
                        dropped = dropped)))
}

## Equal-weight Cauchy combination using both log tails of each p-value.
## Keeping the signed tangent terms on a common scale allows a representable
## combined p-value even when the corresponding statistic is too large to
## store. No permutation fallback or artificial p-value clamp is used.
riposte_cauchy_log_tails <- function(log_p, log_1mp) {
  positive <- log_p < log(0.5)
  negative <- log_p > log(0.5)
  signs <- as.numeric(positive) - as.numeric(negative)
  log_tail <- pmin(log_p, log_1mp)
  log_terms <- rep(-Inf, length(log_p))
  nonzero <- signs != 0

  ## cot(pi * p) is positive below 1/2; above 1/2 its magnitude is
  ## cot(pi * (1-p)). Below 1e-8, cot(x) = 1/x to double precision.
  small <- nonzero & log_tail < log(1e-8)
  log_terms[small] <- -log_tail[small] - log(pi)
  regular <- nonzero & !small
  log_terms[regular] <- log(1 / tan(pi * exp(log_tail[regular])))

  ## At an exact p-value of 1 the defining tangent has limit -Inf, and
  ## the combined upper-tail probability is 1. Opposite infinite terms
  ## have no defined sum, so report that case rather than invent a value.
  infinite <- is.infinite(log_terms) & log_terms > 0
  if (any(infinite)) {
    directions <- unique(signs[infinite])
    if (length(directions) > 1L)
      stop("the asymptotic Cauchy combination has both positive and negative ",
           "infinite terms; use engine = \"permute\".", call. = FALSE)
    return(list(statistic = directions * Inf,
                p.value = if (directions > 0) 0 else 1))
  }

  largest <- max(log_terms)
  if (largest == -Inf) return(list(statistic = 0, p.value = 0.5))
  scaled_mean <- mean(signs * exp(log_terms - largest))
  if (scaled_mean == 0) return(list(statistic = 0, p.value = 0.5))
  direction <- sign(scaled_mean)
  log_magnitude <- largest + log(abs(scaled_mean))
  statistic <- direction * exp(log_magnitude)

  ## For large |T|, its small Cauchy tail is 1/(pi*|T|) to double
  ## precision. Calculating that tail from log(|T|) also handles overflow
  ## in the statistic without rounding a representable p-value to zero.
  if (log_magnitude > log(1e8)) {
    log_small_tail <- -log_magnitude - log(pi)
    p <- if (direction > 0) exp(log_small_tail) else -expm1(log_small_tail)
  } else {
    p <- stats::pcauchy(statistic, lower.tail = FALSE)
  }
  return(list(statistic = statistic, p.value = p))
}

## The chance that the largest standardized sum, in absolute value for a
## two-sided test, reaches `largest` when the sums are jointly normal with null
## correlation matrix R. A statistic that copies another (correlation 1, or -1
## for a two-sided test) leaves the largest unchanged but makes R singular, so
## the copies count once, as in riposte_pairs_bound(). The integral comes from
## mvtnorm's Genz-Bretz algorithm with a fixed seed, so a call gives the same
## number every time.
riposte_max_normal_p <- function(largest, R, alternative = "two.sided") {
  k <- ncol(R)
  copy <- function(r) if (alternative == "two.sided") abs(abs(r) - 1) < 1e-10 else abs(r - 1) < 1e-10
  dup <- vapply(seq_len(k), function(j) any(copy(R[j, seq_len(j - 1L)])), logical(1))
  R <- R[!dup, !dup, drop = FALSE]
  k <- ncol(R)
  if (k == 1L)
    return(if (alternative == "two.sided") 2 * stats::pnorm(-largest)
           else stats::pnorm(-largest))
  if (!requireNamespace("mvtnorm", quietly = TRUE))
    stop("the large-sample max needs the mvtnorm package; install it or use ",
         "engine = \"permute\".", call. = FALSE)
  lower <- if (alternative == "two.sided") rep(-largest, k) else rep(-Inf, k)
  inside <- mvtnorm::pmvnorm(lower = lower, upper = rep(largest, k), corr = R,
                             algorithm = mvtnorm::GenzBretz(maxpts = 1e5, abseps = 1e-6),
                             seed = 1)
  max(0, min(1, 1 - inside[[1]]))
}

## ---- the min-p under the normal approximation ----------------------------------

## The null mean and covariance of the treated sums of `scores` and, for each
## column of `block_scores`, of each block's treated sum of that score's
## departures from its block mean. Within block b, with m_b of n_b units
## treated, the treated sums of any two centered scores have covariance
## m_b (n_b - m_b) / (n_b - 1) x (1 / n_b) x the sum over the block of their
## product, and sums from different blocks are independent (Strasser and Weber).
## A block enters a block score's sums only if it has treated and control units
## and the score varies there. Returns Sigma, mu, and for each block score the
## positions of its per-block sums.
riposte_joint_null_cov <- function(scores, z, block, block_scores = NULL) {
  scores <- as.matrix(scores)
  z <- as.numeric(z)
  mom <- riposte_sw_moments(scores, z, block)
  K <- ncol(scores)
  if (is.null(block_scores)) return(list(Sigma = mom$Sigma, mu = mom$mu, cols = list()))
  block_scores <- as.matrix(block_scores)
  idx <- split(seq_along(z), block)
  ## per block score, the usable blocks and each one's centered score and weight
  pieces <- list()
  cols <- list()
  for (j in seq_len(ncol(block_scores))) {
    here <- integer(0)
    for (b in seq_along(idx)) {
      ix <- idx[[b]]
      n_b <- length(ix); m_b <- sum(z[ix])
      if (n_b < 2L || m_b == 0 || m_b == n_b) next
      a <- block_scores[ix, j] - mean(block_scores[ix, j])
      if (sum(a^2) <= 0) next
      pieces[[length(pieces) + 1L]] <- list(ix = ix, a = a,
                                           w = m_b * (n_b - m_b) / (n_b - 1) / n_b)
      here <- c(here, K + length(pieces))
    }
    cols[[colnames(block_scores)[j]]] <- here
  }
  d <- K + length(pieces)
  Sigma <- matrix(0, d, d)
  Sigma[seq_len(K), seq_len(K)] <- mom$Sigma
  for (p in seq_along(pieces)) {
    pc <- pieces[[p]]
    sc <- scores[pc$ix, , drop = FALSE]
    sc <- sweep(sc, 2, colMeans(sc))
    Sigma[seq_len(K), K + p] <- Sigma[K + p, seq_len(K)] <- pc$w * colSums(sc * pc$a)
    for (q in seq_len(p)) {
      if (!identical(pieces[[q]]$ix, pc$ix)) next
      Sigma[K + p, K + q] <- Sigma[K + q, K + p] <- pc$w * sum(pc$a * pieces[[q]]$a)
    }
  }
  list(Sigma = Sigma, mu = c(mom$mu, numeric(length(pieces))), cols = cols,
       pieces = pieces)
}

## The symmetric square root of a correlation matrix C: the matrix A with
## A = A' and A A = C. riposte_minp_normal() multiplies independent standard
## normal numbers by it to draw from N(0, C).
##
## Why this root and not V diag(sqrt(lambda)), which riposte used through
## 0.0.0.9016. eigen() may return each eigenvector with either sign, and any
## orthonormal basis of the eigenspace of a repeated eigenvalue, and linear
## algebra libraries differ in which they return. V diag(sqrt(lambda)) changes
## with those choices, so two machines turned the same random numbers into
## different draws: on 2026-12-03 koelsch and tripel gave min-p p-values up to
## 0.00325 apart for one seed. V diag(sqrt(lambda)) V' does not change with
## them, because it is the only symmetric positive semidefinite square root C
## has.
##
## An eigenvalue below d x (the largest eigenvalue) x machine epsilon counts as
## zero, d being the number of rows. A zero eigenvalue comes back from eigen()
## as something like 1e-17 on one machine and -1e-17 on another, and
## sqrt(1e-17) is 3e-9, which would otherwise enter the root on the first
## machine only.
##
## `e` is eigen(C, symmetric = TRUE). It is an argument so that a test can
## pass the decomposition another machine would return.
riposte_normal_root <- function(C, e = eigen(C, symmetric = TRUE)) {
  lambda <- e$values
  lambda[lambda < length(lambda) * max(lambda, 0) * .Machine$double.eps] <- 0
  A <- e$vectors %*% (sqrt(lambda) * t(e$vectors))
  ## A is symmetric in exact arithmetic; averaging with its transpose removes
  ## the rounding that would make A and t(A) differ in the last digit
  (A + t(A)) / 2
}

## The min-p with every p-value from the normal or chi-square formula, referred
## to `ndraws` draws of the standardized statistics from their joint normal
## approximation instead of to redrawn assignments (Jake's task of 2026-11-06).
## Under the normal model each formula p-value is exactly uniform. The observed
## smallest p-value counts as one more draw, as the permutation p-values do.
riposte_minp_normal <- function(scores, z, block, alternative = "two.sided",
                                quadratic = TRUE, block_scores = NULL, ndraws = 1999L) {
  if (quadratic && alternative != "two.sided") riposte_minp_one_sided_error(alternative)
  if (!is.null(block_scores) && alternative != "two.sided")
    riposte_minp_block_one_sided_error(alternative)
  K <- ncol(scores)
  jc <- riposte_joint_null_cov(scores, z, block, block_scores)
  ## the observed sums: the treated sums of the scores, then each block's
  ## treated sum of a block score's departures
  obs <- c(drop(crossprod(as.numeric(z), scores)),
           vapply(jc$pieces, function(pc) sum(z[pc$ix] * pc$a), numeric(1))) - jc$mu
  sdv <- sqrt(diag(jc$Sigma))
  C <- jc$Sigma / outer(sdv, sdv)
  ## root is symmetric, so multiplying the rows of normal numbers by it gives
  ## rows that are N(0, root root') = N(0, C)
  root <- riposte_normal_root(C)
  X <- rbind(obs / sdv,
             matrix(stats::rnorm(ndraws * ncol(C)), ndraws, ncol(C)) %*% root)
  S <- X[, seq_len(K), drop = FALSE]
  logP <- if (alternative == "two.sided")
    stats::pchisq(S^2, df = 1, lower.tail = FALSE, log.p = TRUE)
  else stats::pnorm(if (alternative == "greater") S else -S, lower.tail = FALSE, log.p = TRUE)
  logP <- matrix(logP, nrow = nrow(X), dimnames = list(NULL, colnames(scores)))
  df <- NA_integer_
  if (quadratic) {
    inv <- riposte_std_pinv(jc$Sigma[seq_len(K), seq_len(K), drop = FALSE])
    q <- rowSums((S %*% inv$R_pinv) * S)
    df <- inv$rank
    logP <- cbind(logP, quadratic = stats::pchisq(q, df = df, lower.tail = FALSE, log.p = TRUE))
  }
  for (nm in names(jc$cols)) {
    cj <- jc$cols[[nm]]
    if (!length(cj)) next
    stat <- rowSums(X[, cj, drop = FALSE]^2)
    logP <- cbind(logP, stats::pchisq(stat, df = length(cj), lower.tail = FALSE, log.p = TRUE))
    colnames(logP)[ncol(logP)] <- paste0("block_", nm)
  }
  smallest <- apply(logP, 1, min)
  list(statistic = exp(smallest[[1]]), p.value = riposte_perm_pvalue(-smallest),
       which = colnames(logP)[which.min(logP[1, ])],
       component_p = stats::setNames(exp(logP[1, ]), colnames(logP)),
       pvalue = "asymptotic", quadratic = quadratic, df = df)
}
