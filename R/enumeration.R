# Check these before the matched-pair tests can take over or any
# sampler can change the random seed. Even an explicit Monte Carlo
# default could mean the caller expects draws.
riposte_check_enumeration <- function(has_nresample, has_sampler, seed, adjust,
                                      gamma, statistic) {
  if (has_nresample) { stop("Omit nresample for enumeration.", call. = FALSE) }
  if (has_sampler) { stop("Omit sampler for enumeration.", call. = FALSE) }
  if (!is.null(seed)) { stop("Omit seed for enumeration.", call. = FALSE) }
  if (!is.null(adjust)) { stop("Enumeration requires adjust = NULL.", call. = FALSE) }
  if (!is.null(gamma)) { stop("Enumeration requires gamma = NULL.", call. = FALSE) }
  if (statistic == "adaptive") {
    stop('Enumeration does not support statistic = "adaptive".', call. = FALSE)
  }
}

# Like riposte_test_exact(), this takes a parsed design with exact
# outcomes. In a cluster experiment each row already represents a cluster.
# The caller validates the alternative and component rule as in
# riposte_test() and supplies one of its six unadjusted combinations.
# The adaptive test has its own routines for matched pairs.
riposte_test_enumerated <- function(des, representations, statistic, screen,
                                    alternative = "two.sided", minp_pvalue = "midp",
                                    minp_quadratic = alternative == "two.sided",
                                    minp_block = NULL, batch_size = NULL) {
  riposte_require_fastRI('engine = "enumerate"')
  if (is.null(batch_size)) {
    batch_size <- min(1024L, max(1L, floor(1e6 / length(des$z))))
  }
  if (alternative != "two.sided" && statistic %in% c("quadratic", "screen", "hybrid")) {
    stop("A one-sided test requires minp, max or cauchy.", call. = FALSE)
  }

  # Let fastRI enforce its work and memory limits before we allocate
  # storage for the results. Count the choices independently so we can
  # detect a list that ends early. A fixed block contributes one choice.
  draw <- fastRI::exact_assignment_batches(des$z, strata = des$block, batch_size = batch_size)
  sizes <- tabulate(des$block, nbins = nlevels(des$block))
  treated <- tabulate(des$block[des$z == 1], nbins = length(sizes))
  total <- prod(choose(sizes, treated))

  # A plain generator supplies random draws. Mark the complete list
  # explicitly so the same scoring code can use either source.
  draws <- structure(list(draw = draw, total = total), class = "riposte_enumeration")
  fit <- riposte_test_exact(des, representations, draws, statistic, screen, alternative,
                            minp_pvalue, minp_quadratic, minp_block)
  fit$enumerated <- TRUE
  fit$n_assignments <- total
  fit
}

riposte_over_enumeration <- function(z, draws, fun) {
  # All combinations compare with the first row. Store the sums for
  # every assignment so component p-values use the whole distribution.
  observed <- fun(matrix(z, ncol = 1L))
  rows <- matrix(NA_real_, nrow = draws$total, ncol = ncol(observed))
  rows[1L, ] <- observed
  scored <- 1L
  matches <- 0L
  repeat {
    G <- draws$draw()
    if (is.null(G)) { break }

    # Match the treatment labels unit by unit. Distinct assignments
    # can tie on every statistic and must retain their full weight.
    same <- colSums(G != z) == 0L
    if (any(same)) {
      matches <- matches + sum(same)
      if (matches > 1L) {
        stop("The observed assignment occurs more than once.", call. = FALSE)
      }
      G <- G[, !same, drop = FALSE]
      if (ncol(G) == 0L) { next }
    }
    if (scored + ncol(G) > draws$total) {
      stop("Too many assignments for this design.", call. = FALSE)
    }
    rows[scored + seq_len(ncol(G)), ] <- fun(G)
    scored <- scored + ncol(G)
  }
  if (matches != 1L || scored != draws$total) {
    stop("The assignment list is incomplete.", call. = FALSE)
  }
  rows
}
