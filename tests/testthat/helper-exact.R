## helper-exact.R --- exact answers for the tests of riposte's comparisons.
##
## The tests of test-exact-ties.R compare riposte's mid-p and randomization
## p-values with answers computed here in exact arithmetic with gmp. Nothing
## here calls riposte's own exact code, so a mistake there cannot reproduce
## itself in the answer it is checked against. Every function works on
## outcomes given as exact fractions (gmp's bigq), so the caller decides what
## the recorded outcomes are: decimals read as fractions with a power of 10
## below, or numbers drawn by rnorm() read as R stores them.

## Decimal outcomes recorded with `places` decimal places, as exact fractions.
exact_decimals <- function(y, places) {
  gmp::as.bigq(round(y * 10^places), 10^places)
}

## The six default representations of one block's exact outcomes, computed
## from their definitions. The distances use the n x n differences, which is
## slow but leaves nothing to a clever formula.
exact_block_scores <- function(yq) {
  n <- length(yq)
  yd <- as.numeric(yq)                       # orders the exact values correctly
  rk <- gmp::as.bigq(rank(yd, ties.method = "average"))
  absdiff_sum <- function(v) {
    out <- gmp::as.bigq(rep(0, n))
    for (i in seq_len(n)) {
      d <- v - v[i]
      neg <- as.logical(d < 0)
      d[neg] <- -d[neg]
      out[i] <- sum(d)
    }
    out
  }
  lo <- yq[which.min(yd)]
  hi <- yq[which.max(yd)]
  maxd <- yq - lo
  other <- hi - yq
  bigger <- as.logical(other > maxd)
  maxd[bigger] <- other[bigger]
  ## Huber's psi: departure from the median in units of the MAD, held within
  ## +/- 1.345, with the constants read as the decimals they are written as
  med_of <- function(v) {
    s <- v[order(as.numeric(v))]
    m <- length(s)
    if (m %% 2 == 1) { s[(m + 1) / 2] } else { (s[m / 2] + s[m / 2 + 1]) / 2 }
  }
  center <- med_of(yq)
  dev <- yq - center
  absdev <- dev
  neg <- as.logical(dev < 0)
  absdev[neg] <- -dev[neg]
  scale <- gmp::as.bigq(14826, 10000) * med_of(absdev)
  if (scale == 0) { scale <- sum(absdev) / n }
  huber <- if (scale == 0) gmp::as.bigq(rep(0, n)) else dev / scale
  k <- gmp::as.bigq(1345, 1000)
  if (scale != 0) {
    huber[as.logical(huber > k)] <- k
    huber[as.logical(huber < -k)] <- -k
  }
  list(raw = yq, rank = rk,
       mean_dist = absdiff_sum(yq) / (n - 1),
       mean_rank_dist = absdiff_sum(rk) / (n - 1),
       max_dist = maxd, huber = huber)
}

## Within-block centred exact scores for every unit, one list element per
## representation, in the order of riposte_reps_default().
exact_scores_all <- function(yq, block) {
  n <- length(yq)
  out <- NULL
  for (ix in split(seq_len(n), block)) {
    b <- exact_block_scores(yq[ix])
    if (is.null(out)) {
      out <- lapply(b, function(s) { gmp::as.bigq(rep(0, n)) })
    }
    for (nm in names(b)) {
      out[[nm]][ix] <- b[[nm]] - sum(b[[nm]]) / length(ix)
    }
  }
  out
}

## Exact treated sums of centred scores s (bigq) at every column of G.
exact_sums <- function(s, G) {
  gmp::crossprod(gmp::as.bigz(G), s)[, 1]
}

## Exact mid-p and randomization p-values of each entry of a bigq vector v
## among all its entries, with large values extreme after the orientation of
## `alternative`. Every comparison is exact.
exact_pvalues <- function(v, alternative = "two.sided", rule = "midp") {
  a <- switch(alternative,
              two.sided = { neg <- as.logical(v < 0); w <- v; w[neg] <- -v[neg]; w },
              greater = v,
              less = -v)
  n <- length(a)
  more <- vapply(seq_len(n), function(i) { sum(as.logical(a > a[i])) }, numeric(1))
  same <- vapply(seq_len(n), function(i) { sum(as.logical(a == a[i])) }, numeric(1))
  if (rule == "midp") { (more + 0.5 * same) / n } else { (more + same) / n }
}

## Each outcome read as the decimal R prints at 15 significant digits, as an
## exact fraction. Jake's decision of 2026-12-14: this is how riposte reads
## outcomes unless the user states the decimal places. Written from the
## printed digits, so that it shares nothing with riposte's own reading.
exact_read15 <- function(y) {
  s <- sprintf("%.14e", y)
  digits <- sub(".", "", sub("e.*", "", s), fixed = TRUE)   # 15 digits, with sign
  power <- as.integer(sub(".*e", "", s)) - 14L
  ten <- gmp::as.bigz(10)
  gmp::as.bigq(gmp::as.bigz(digits) * ten^pmax(power, 0L), ten^pmax(-power, 0L))
}

## The exact null covariance of the treated sums of centred scores (a list of
## bigq vectors, one per representation): within block b with m_b of n_b
## treated, m_b (n_b - m_b) / (n_b (n_b - 1)) times the sum of products.
exact_null_cov <- function(scores, block, z) {
  K <- length(scores)
  Sigma <- gmp::matrix.bigq(gmp::as.bigq(rep(0, K * K)), K, K)
  for (ix in split(seq_along(z), block)) {
    nb <- length(ix)
    mb <- sum(z[ix])
    if (nb < 2 || mb == 0 || mb == nb) { next }
    w <- gmp::as.bigq(mb * (nb - mb), nb * (nb - 1))
    for (a in seq_len(K)) {
      for (b in seq_len(K)) {
        Sigma[a, b] <- Sigma[a, b] + w * sum(scores[[a]][ix] * scores[[b]][ix])
      }
    }
  }
  Sigma
}

## The quadratic combination by Jake's rule of 2026-12-14. Take the sums in
## the order listed. Keep a sum only if the share of its null variance not
## explained by the sums already kept, 1 - R^2, exceeds 2^-26. Then
## c' Sigma^-1 c from the kept sums, at every column of G. Returns the names
## kept and the exact values.
exact_quadratic <- function(scores, block, G) {
  Sigma <- exact_null_cov(scores, block, G[, 1])
  kept <- integer(0)
  for (j in seq_along(scores)) {
    if (Sigma[j, j] == 0) { next }
    if (length(kept) == 0L) { kept <- j; next }
    cross <- gmp::matrix.bigq(Sigma[kept, j], length(kept), 1)
    coef <- gmp::solve.bigq(Sigma[kept, kept], cross)
    explained <- sum(cross[, 1] * coef[, 1])
    if ((1 - explained / Sigma[j, j]) > gmp::as.bigq(1, gmp::as.bigz(2)^26)) {
      kept <- c(kept, j)
    }
  }
  Sinv <- gmp::solve.bigq(Sigma[kept, kept])
  C <- gmp::matrix.bigq(do.call(c, lapply(kept, function(j) { exact_sums(scores[[j]], G) })),
                        ncol(G), length(kept))
  CS <- gmp::`%*%`(C, Sinv)
  q <- gmp::as.bigq(rep(0, ncol(G)))
  for (j in seq_along(kept)) { q <- q + CS[, j] * C[, j] }
  list(kept = names(scores)[kept], q = q)
}
