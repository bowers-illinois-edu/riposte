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
