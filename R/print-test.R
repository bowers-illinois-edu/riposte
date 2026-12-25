## Report which reference was used, so an approximate p-value cannot be
## mistaken for a count from randomized assignments.

#' @export
print.riposte_test <- function(x, ...) {
  cat("riposte test of the sharp null of no effect\n")
  if (isTRUE(x$pair_test)) {
    cat(sprintf(" %d matched pairs; one-sided (%s)\n", x$nblocks, x$alternative))
    approximate <- x$combination != "adaptive" && x$engine == "asymptotic"
    if (x$combination == "adaptive")
      cat(sprintf(" exact adaptive test (Brown and Noether), Gamma = %g\n", x$gamma))
    else if (!approximate)
      cat(sprintf(" testing one hypothesis twice, Gamma = %g (%s)\n", x$gamma,
                  if (isTRUE(x$enumerated)) "all sign patterns, exact"
                  else sprintf("%d random sign patterns", x$nresample)))
    else
      cat(sprintf(" testing one hypothesis twice, Gamma = %g (normal approximation)\n",
                  x$gamma))
    cat(sprintf(" statistic = %.4f, %s%sp-value = %.4g\n", x$statistic,
                if (approximate) "approximate " else "",
                if (x$gamma > 1) "upper bound on " else "", x$p.value))
    ## the decision at alpha is a different valid test from the p-value and can
    ## disagree with it, so show both
    if (x$combination == "adaptive")
      cat(sprintf(" Rosenbaum's p-value (smallest level that rejects) = %.4g\n",
                  x$adaptive$rosenbaum_p))
    if (x$combination == "adaptive")
      cat(sprintf(" rejects at alpha = %g: %s (critical values kB = %d, kT = %d)\n",
                  x$adaptive$alpha, if (x$adaptive$reject) "yes" else "no",
                  as.integer(x$adaptive$kB), as.integer(x$adaptive$kT)))
    return(invisible(x))
  }
  enumerated <- isTRUE(x$engine == "enumerate")
  if (enumerated || isTRUE(x$engine == "asymptotic")) {
    blocks <- ngettext(x$nblocks, "block", "blocks")
    if (isTRUE(x$clustered)) {
      cat(sprintf("  %d units in %d clusters in %d %s\n",
                  x$n_units, x$n_clusters, x$nblocks, blocks))
    } else {
      cat(sprintf("  %d units in %d %s\n", x$n, x$nblocks, blocks))
    }
  }
  if (enumerated) {
    unit <- if (isTRUE(x$clustered)) { "cluster " } else { "" }
    cat(sprintf("  Exact enumeration of all %d %sassignments\n", x$n_assignments, unit))
  } else if (isTRUE(x$engine == "asymptotic")) {
    reference <- switch(x$combination,
      quadratic = sprintf("chi-square, df = %d", x$df),
      max = "multivariate normal",
      minp = sprintf("%d draws from the joint normal approximation", x$nresample),
      if (!is.null(x$cauchy_cap))
        sprintf("standard Cauchy, p-values above %g entered as %g", x$cauchy_cap, x$cauchy_cap)
      else "standard Cauchy")
    cat(sprintf("  asymptotic engine (%s; no re-randomization)\n", reference))
  } else if (isTRUE(x$engine == "saddlepoint"))
    cat(sprintf("  %d units in %d blocks; saddlepoint engine (no re-randomization)\n",
                x$n, x$nblocks))
  else if (isTRUE(x$clustered))
    cat(sprintf("  %d units in %d clusters in %d blocks; %d cluster re-randomizations\n",
                x$n_units, x$n_clusters, x$nblocks, x$nresample))
  else
    cat(sprintf("  %d units in %d blocks; %d re-randomizations\n",
                x$n, x$nblocks, x$nresample))
  if (identical(x$sampler, "fastRI")) {
    cat("  assignment sampler: fastRI (cpp_smaller)\n")
  }
  if (!is.null(x$reading)) { cat(sprintf("  outcomes: %s\n", x$reading)) }
  combo <- x$combination
  if (x$requested == "screen") {
    how <- if (!is.null(x$screen) && x$screen$method == "shrink")
      sprintf("shrink, lambda = %.3f", x$screen$lambda)
    else sprintf("threshold, chose %s", combo)
    cat(sprintf("  screen (%s); condition number %.1f\n", how, x$condition))
  }
  cat(sprintf("  combination: %s\n", combo))
  if (identical(combo, "minp") && !is.null(x$minp)) {
    ## the rule decides what the guarantee is (riposte_minp_control()), so say it
    rule <- switch(x$minp$pvalue, midp = "mid-p values",
                   randomization = "randomization p-values",
                   asymptotic = "normal and chi-square tail p-values")
    blocks <- if (length(x$minp$block))
      sprintf("; block statistic of %s", paste(x$minp$block, collapse = ", ")) else ""
    cat(sprintf("  min-p over %d p-values (%s; quadratic combination %s%s)\n",
                length(x$component_p), rule,
                if (isTRUE(x$minp$quadratic)) "included" else "left out", blocks))
  }
  if (!is.null(x$alternative) && x$alternative != "two.sided")
    cat(sprintf("  alternative: %s (treated-score sums %s their re-randomization mean)\n",
                x$alternative,
                if (x$alternative == "less") "below" else "above"))
  if (isTRUE(x$adjusted))
    cat(sprintf("  covariance-adjusted (%s)\n",
                if (isTRUE(x$refit)) "refit per permutation, exact"
                else "fit once, fixed residuals -- not exact if the learner overfits"))
  if (enumerated) {
    cat(sprintf("  statistic = %.6g,  p-value = %.6g\n", x$statistic, x$p.value))
  } else if (isTRUE(x$engine == "asymptotic")) {
    cat(sprintf("  statistic = %.4f,  approximate p-value = %.6g\n",
                x$statistic, x$p.value))
  } else {
    cat(sprintf("  statistic = %.4f,  p-value = %.4f\n", x$statistic, x$p.value))
  }
  if (isTRUE(x$engine == "saddlepoint"))
    cat(sprintf("  (saddlepoint %s p-value; approximate, no re-randomization)\n",
                combo))
  if (length(x$dropped))
    cat("  dropped (constant under the design): ",
        paste(x$dropped, collapse = ", "), "\n")
  invisible(x)
}
