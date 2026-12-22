## The refits give us one row of treated sums per assignment. Two different
## rows can have the same quadratic. Rounding the pooled covariance or its
## inverse can separate them. Start with the numbers R stored after each
## refit. We cannot undo any rounding in those refits.

riposte_pooled_q <- function(Tmat, lambda = 0) {
  n <- nrow(Tmat)
  k <- ncol(Tmat)
  sums <- lapply(seq_len(k), function(j) {
    ## Each denominator is a power of two. Multiplying by the largest
    ## clears them all. A further factor of n clears the pooled mean.
    ## Scaling a column and its covariance together leaves Q unchanged.
    v <- gmp::as.bigq(Tmat[, j])
    x <- gmp::numerator(v * max(gmp::denominator(v)))
    list(num = n * x - sum(x), den = gmp::as.bigz(1))
  })

  ## Include the observed row and every copy of each repeated draw.
  Sigma <- gmp::matrix.bigq(gmp::as.bigq(rep(0, k * k)), k, k)
  for (a in seq_len(k)) {
    for (b in seq_len(a)) {
      product <- sum(sums[[a]]$num * sums[[b]]$num)
      Sigma[a, b] <- gmp::as.bigq(product, n - 1L)
      Sigma[b, a] <- Sigma[a, b]
    }
  }
  ## Use the same ordered 2^-26 rule as the unadjusted quadratic.
  ## Rescaling each column also leaves the unexplained shares unchanged.
  riposte_exact_q(sums, Sigma, lambda)
}

## Only the adjusted test estimates both moments from these very rows.
## Callers with externally supplied moments must use those moments.
riposte_q_distribution <- function(Tmat, mu, Sigma, pooled = FALSE, lambda = 0) {
  if (pooled) {
    q <- riposte_pooled_q(Tmat, lambda)
    return(list(num = q$num, den = q$den, df = length(q$kept)))
  }
  inv <- riposte_std_pinv(Sigma)
  list(value = riposte_q_from_T(Tmat, mu, inv), df = inv$rank)
}

## Keep a common denominator until after comparing assignments. Only
## the reported statistic and the chi-square approximation need doubles.
riposte_q_logp <- function(q, rule) {
  if (rule == "asymptotic") {
    value <- if (is.null(q$num)) { q$value } else { riposte_exact_double(q$num, q$den) }
    return(stats::pchisq(value, df = q$df, lower.tail = FALSE, log.p = TRUE))
  }
  log(riposte_q_p(q, rule))
}

riposte_q_p <- function(q, rule) {
  if (!is.null(q$num)) { return(riposte_exact_p(q$num, rule)) }
  if (rule == "midp") { return(riposte_midp(q$value, "greater")) }
  riposte_randp(q$value, "greater")
}
