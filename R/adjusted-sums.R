## Work from the treated sums R stored after each refit. The pooled
## mean need not be representable in R. Rounding it before subtraction
## can split a tie or make distinct departures equal.
riposte_pooled_sums <- function(Tmat) {
  n <- nrow(Tmat)
  sums <- lapply(seq_len(ncol(Tmat)), function(j) {
    ## Denominators of stored values are powers of two. The largest
    ## clears them all. Multiplying by n also clears the pooled mean.
    ## We can use these whole numbers directly for ranks and mid-p.
    v <- gmp::as.bigq(Tmat[, j])
    x <- gmp::numerator(v * max(gmp::denominator(v)))
    list(num = n * x - sum(x), den = gmp::as.bigz(1))
  })
  stats::setNames(sums, colnames(Tmat))
}

## Compute the covariance in the same units as the centered sums.
## The column scales cancel in standardized scores, the quadratic and
## its rule for keeping scores. Include the observation and every copy
## of each draw. Only the quadratic needs the off-diagonal entries.
riposte_pooled_cov <- function(sums, diagonal_only = FALSE) {
  n <- length(sums[[1L]]$num)
  k <- length(sums)
  Sigma <- gmp::matrix.bigq(gmp::as.bigq(rep(0, k * k)), k, k)
  for (a in seq_len(k)) {
    columns <- if (diagonal_only) { a } else { seq_len(a) }
    for (b in columns) {
      product <- sum(sums[[a]]$num * sums[[b]]$num)
      Sigma[a, b] <- gmp::as.bigq(product, n - 1L)
      Sigma[b, a] <- Sigma[a, b]
    }
  }
  Sigma
}

riposte_pooled_q <- function(Tmat, lambda = 0) {
  sums <- riposte_pooled_sums(Tmat)
  riposte_exact_q(sums, riposte_pooled_cov(sums), lambda)
}
