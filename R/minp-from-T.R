## With adjustment the observations and redraws provide the moments.
## If the caller supplies external moments, keep those for every row.
riposte_minp_from_T <- function(Tmat, alternative = "two.sided", pvalue = "midp",
                                quadratic = FALSE, mu = NULL, Sigma = NULL, pooled = FALSE) {
  if (quadratic && alternative != "two.sided") { riposte_minp_one_sided_error(alternative) }
  if (pooled) {
    sums <- riposte_pooled_sums(Tmat)
    if (quadratic || pvalue == "asymptotic") {
      Sigma <- riposte_pooled_cov(sums, diagonal_only = !quadratic)
    }
    return(riposte_minp_from_sums(sums, Sigma, alternative, pvalue, quadratic))
  }
  if (is.null(mu)) { mu <- numeric(ncol(Tmat)) }
  if (is.null(Sigma) && (quadratic || pvalue == "asymptotic")) {
    stop("the quadratic combination and the asymptotic rule need the null ",
         "covariance of the treated sums.", call. = FALSE)
  }
  D <- sweep(Tmat, 2, mu)
  logP <- switch(
    pvalue,
    midp = log(apply(D, 2, riposte_midp, alternative = alternative)),
    randomization = log(apply(D, 2, riposte_randp, alternative = alternative)),
    asymptotic = {
      sdv <- sqrt(pmax(diag(Sigma), 0))
      sdv[sdv == 0] <- Inf                 # a sum with no variance never departs
      z <- sweep(D, 2, sdv, "/")
      if (alternative == "two.sided") {
        stats::pchisq(z^2, df = 1, lower.tail = FALSE, log.p = TRUE)
      } else {
        stats::pnorm(if (alternative == "greater") { z } else { -z },
                     lower.tail = FALSE, log.p = TRUE)
      }
    })
  logP <- matrix(logP, nrow = nrow(Tmat), dimnames = list(NULL, colnames(Tmat)))
  df <- NA_integer_
  if (quadratic) {
    q <- riposte_q_distribution(Tmat, mu, Sigma)
    df <- q$df
    logP <- cbind(logP, quadratic = riposte_q_logp(q, pvalue))
  }
  riposte_minp_smallest(logP, pvalue, quadratic, df)
}
