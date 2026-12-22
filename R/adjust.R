## adjust.R --- controls-only covariance adjustment (Regression Without Regrets).
##
## THE POINT. Fit a learner on the CONTROL units only, residualize the outcome,
## and refer the combined statistic on the residuals to the randomization
## distribution by REFITTING the learner inside every re-randomization. Refitting
## per permutation is what keeps the test exact for ANY learner: under the sharp
## null the outcomes are fixed, so the statistic is a deterministic function of
## (assignment, outcomes, covariates), and its randomization distribution is
## exact regardless of how the learner behaves. The fit-once / fixed-residual
## shortcut breaks exactness when the learner overfits, because the residuals then
## carry information about the observed assignment (see the size tests).
##
## WHY THE COMBINED ADJUSTED TEST IS EXACT (resolved; see
## dev/theory-adjusted-exactness.md for the proposition, proof, and simulation
## evidence). The closed-form Strasser-Weber moments do NOT apply here --- the
## residual scores change from draw to draw, so the metric mu/Sigma must be
## estimated. But exact LEVEL does not need the closed-form metric. Under the
## sharp null Y is fixed, so refitting per draw makes T(z) a deterministic
## function of z; the observed and the draws are then exchangeable; and if the
## metric (mu, Sigma) is a SYMMETRIC function of the full set of statistics
## (observed + draws POOLED), the combined statistic is permutation-equivariant
## and its p-value is exactly valid for any nresample and any measurable learner.
## Two consequences:
##   - Use POOLED moments, not draws-only. Draws-only leaves the observed
##     out-of-sample to its own metric and breaks the symmetry -> anti-conservative
##     (size ~0.12 vs 0.05 at small nresample). riposte_adjusted_combination pools.
##   - The SCREEN stays exact under adjustment. Its condition number is no longer
##     "ancillary" in the closed-form sense (it depends on the realized draws), but
##     it is a symmetric function of the exchangeable pooled set, which is the
##     property the validity argument actually needs.
## "Exact" means exact LEVEL (finite-sample validity), not that the p-value equals
## the full-enumeration value: it is a Monte-Carlo permutation p-value, valid for
## any nresample, whose metric noise affects power but not level.
##
## CLUSTERS and the few-cluster SE are deferred (propertee handles the
## design-based SE; the cluster variance is open work).

#' Covariance-adjustment specification
#'
#' Bundles the covariates, the learner, and whether to refit per permutation.
#' Pass the result as `adjust =` to [riposte_test()], or pass a bare one-sided
#' covariate formula and let [riposte_test()] wrap it with the default learner.
#'
#' @param covariates a one-sided formula of covariates, e.g. `~ x1 + x2`.
#' @param learner a learner `(X, Y, control) -> Yhat`; ridge by default. See
#'   [riposte_ridge_learner()].
#' @param refit refit the learner inside every re-randomization (`TRUE`, exact
#'   for any learner) or fit once on the observed controls and permute the fixed
#'   residuals (`FALSE`, the shortcut that breaks exactness when the learner
#'   overfits --- kept for comparison).
#' @return a `riposte_adjust` specification.
#' @export
riposte_adjust <- function(covariates, learner = riposte_ridge_learner(), refit = TRUE) {
  if (!inherits(covariates, "formula"))
    stop("`covariates` must be a one-sided formula, e.g. ~ x1 + x2.", call. = FALSE)
  structure(list(covariates = covariates, learner = learner, refit = refit),
            class = "riposte_adjust")
}

#' Build the covariate matrix from a one-sided formula
#' @keywords internal
#' @noRd
## Two units in one block with the same outcome and the same covariates are
## interchangeable: the treated and control groups hold the same data whichever of
## them is treated. R's rounding can still give the two assignments different
## statistics. So for each assignment riposte computes the statistics at one
## assignment that stands for all that hold the same data: within every group of
## interchangeable units the first ones in the data are the treated ones. The
## learner then gets the same input for all of them, and they tie. The statistics
## remain a function of the assignment, the outcomes, and the covariates, so the
## test keeps its level for any learner. Returns a function from a matrix of
## assignments to the matrix of their stand-ins.
riposte_stand_in <- function(y, X, block) {
  ## match() numbers the distinct values of a column without rounding them
  parts <- c(list(as.integer(as.factor(block)), match(y, unique(y))),
             lapply(seq_len(ncol(X)), function(j) { match(X[, j], unique(X[, j])) }))
  group <- do.call(paste, parts)
  shared <- Filter(function(ix) { length(ix) > 1L }, split(seq_along(y), group))
  function(G) {
    for (ix in shared) {
      treated <- colSums(G[ix, , drop = FALSE])
      G[ix, ] <- outer(seq_along(ix), treated, function(i, m) { as.numeric(i <= m) })
    }
    G
  }
}

riposte_covariate_matrix <- function(covariates, data) {
  mm <- stats::model.matrix(covariates, as.data.frame(data))
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}

#' Residual representation statistics across assignments, with refit per draw
#'
#' For each assignment (column of `draws`, column 1 observed): residualize `y`
#' by the learner fit on that assignment's control units, build the
#' within-block-centred representation scores from the residuals, and form each
#' representation's linear statistic at that assignment. Returns the
#' (1 + nresample) x representation matrix the combinations consume. With
#' `refit = FALSE` the learner is fit once on the observed controls and the fixed
#' residual scores are reused for every assignment (the shortcut).
#'
#' @return a list with `stats` (the matrix, row 1 observed) and `kept` (the
#'   representation names retained, from the observed residuals).
#' @keywords internal
#' @noRd
riposte_residual_perm_stats <- function(y, X, block, draws, learner,
                                        representations = riposte_reps_default(),
                                        refit = TRUE, z = NULL, nresample = NULL) {
  y <- as.numeric(y)
  X <- as.matrix(X)
  ## with `draws` NULL the assignments come a batch at a time from the observed
  ## `z` (riposte_over_draws()) and are not kept
  z_obs <- if (is.null(draws)) as.numeric(z) else draws[, 1]
  stand_in <- riposte_stand_in(y, X, block)

  if (!refit) {
    ## fit once on the observed controls, permute the fixed residuals
    e <- y - learner(X, y, stand_in(matrix(z_obs))[, 1] == 0)
    sm <- riposte_score_matrix(e, block, representations)
    ## the residuals R stores stay fixed, so their scores and treated sums can be
    ## computed exactly, as for outcomes that are not adjusted
    scores <- riposte_exact_scores(gmp::as.bigq(e), e, block, representations[sm$kept])
    pieces <- lapply(scores, riposte_exact_pieces)
    stats <- lapply(pieces, function(p) { p$pieces })
    widths <- vapply(stats, ncol, integer(1))
    rows <- riposte_over_draws(z_obs, block, nresample, function(G) {
      crossprod(stand_in(G), do.call(cbind, unname(stats)))
    }, draws = draws)
    ends <- cumsum(widths)
    stats <- vapply(seq_along(pieces), function(k) {
      s <- riposte_exact_assemble(rows[, seq.int(to = ends[k], length.out = widths[k]),
                                       drop = FALSE], pieces[[k]]$den)
      riposte_exact_double(s$num, s$den)
    }, numeric(nrow(rows)))
    stats <- matrix(stats, ncol = length(pieces), dimnames = list(NULL, colnames(sm$scores)))
    return(list(stats = stats, kept = sm$kept))
  }

  ## Compute every representation's linear statistic at every assignment (column 1
  ## observed), refitting the learner per draw. We do NOT drop columns based on the
  ## observed assignment alone: which representations to keep must be a function of
  ## the whole orbit, not of the observed draw, or the column set -- and hence the
  ## combined statistic -- would depend on which assignment is "observed" and the
  ## exactness argument (exchangeability of the B+1 statistics) would break.
  ##
  ## The residuals change with the assignment, and sums of the raw residuals
  ## rarely tie. Rank sums often do, and R's rounding separates them, because the
  ## mean rank distances are fractions. In a block of n_b units a centred rank or
  ## mean rank distance is a whole multiple of 1 / (2 n_b (n_b - 1)). So for these
  ## two riposte adds the whole numbers, separately for each block size, and
  ## puts the sizes together exactly after the last assignment. R adds whole
  ## numbers below 2^53 without rounding, which covers blocks of thousands of
  ## units.
  nm <- names(representations)
  by_rank <- vapply(representations, function(f) {
    riposte_exact_kind(f) %in% c("rank", "mean_rank_dist")
  }, logical(1))
  size_of <- tabulate(block, nlevels(block))[as.integer(block)]
  sizes <- sort(unique(size_of))
  multiple <- 2 * size_of * pmax(1, size_of - 1)
  one_size <- outer(size_of, sizes, `==`) + 0
  stats <- riposte_over_draws(z_obs, block, nresample, function(G) {
    G <- stand_in(G)
    rows <- matrix(0, ncol(G), length(nm) + sum(by_rank) * length(sizes))
    for (b in seq_len(ncol(G))) {
      zb <- G[, b]
      e <- y - learner(X, y, zb == 0)
      Sb <- riposte_centred_scores(e, block, representations)
      treated <- zb == 1
      whole <- round(Sb[, by_rank, drop = FALSE] * multiple)
      rows[b, ] <- c(colSums(Sb[treated, , drop = FALSE]),
                     crossprod(one_size[treated, , drop = FALSE], whole[treated, , drop = FALSE]))
    }
    rows
  }, draws = draws)
  for (k in seq_len(sum(by_rank))) {
    from <- length(nm) + (k - 1L) * length(sizes)
    total <- gmp::as.bigq(rep(0, nrow(stats)))
    for (j in seq_along(sizes)) {
      total <- total + gmp::as.bigq(stats[, from + j], 2 * sizes[j] * max(1, sizes[j] - 1))
    }
    stats[, which(by_rank)[k]] <- as.numeric(total)
  }
  stats <- stats[, seq_along(nm), drop = FALSE]
  dimnames(stats) <- list(NULL, nm)

  ## symmetric selection: drop a representation only if its linear statistic is
  ## constant across the pooled set of assignments (zero pooled variance) -- it
  ## then carries no information and would be a degenerate column. This selection
  ## is a function of all B+1 assignments, so it preserves the exchangeability the
  ## exactness argument needs. It also leaves the pooled covariance with no
  ## zero-variance column for the screen's cov2cor. "Constant" is judged relative
  ## to the size of the statistics themselves, so it does not depend on the
  ## units of Y (issue #1): a fixed cutoff on the variance dropped real
  ## representations when Y was recorded in small units.
  keep <- apply(stats, 2, function(col)
    stats::sd(col) > sqrt(.Machine$double.eps) * max(abs(col)))
  if (!any(keep))
    stop("every representation is constant across the residual re-randomizations; nothing to test.",
         call. = FALSE)
  list(stats = stats[, keep, drop = FALSE], kept = nm[keep])
}

#' Run a combination on residual statistics, with Monte-Carlo moments
#'
#' @keywords internal
#' @noRd
riposte_adjusted_combination <- function(Tmat, statistic, screen_control,
                                         alternative = "two.sided",
                                         minp_pvalue = "midp", minp_quadratic = FALSE) {
  ## POOLED moments (observed + draws). mu and Sigma are symmetric functions of
  ## the full set of statistics, so the combined statistic is permutation-
  ## equivariant and the test stays EXACT under refit-per-permutation (see the
  ## header and dev/theory-adjusted-exactness.md). Using the draws only would make
  ## the observed statistic out-of-sample to its own metric and the test
  ## anti-conservative (badly so at small nresample: size ~0.12 vs 0.05).
  mu <- colMeans(Tmat)
  ## A change in draw order must not change the screen's choice or
  ## shrinkage. Sort only for that calculation. The quadratic itself
  ## uses exact pooled moments of the original rows.
  if (statistic == "screen") {
    rows <- do.call(order, unname(as.list(as.data.frame(Tmat))))
    Sigma <- stats::cov(Tmat[rows, , drop = FALSE])
  } else {
    Sigma <- stats::cov(Tmat)
  }
  riposte_assert_testable(Sigma)

  scr <- riposte_screen(Sigma, screen_control)
  chosen <- statistic
  if (statistic == "screen")
    chosen <- if (scr$method == "threshold") scr$choice else "quadratic"

  res <- switch(
    chosen,
    quadratic = {
      shrink <- statistic == "screen" && scr$method == "shrink"
      lambda <- if (shrink) { scr$lambda } else { 0 }
      riposte_quadratic_from_T(Tmat, mu, Sigma, pooled = TRUE, lambda = lambda)
    },
    cauchy = riposte_cauchy_from_T(Tmat, alternative, mu = mu),
    max    = riposte_max_from_T(Tmat, mu, sqrt(diag(Sigma)), alternative),
    ## the pooled mean, not zero, is the null mean of a refit residual sum
    minp   = riposte_minp_from_T(Tmat, alternative, minp_pvalue, minp_quadratic,
                                 mu = mu, Sigma = Sigma, pooled = TRUE),
    hybrid = riposte_hybrid_from_T(Tmat, mu, Sigma, pooled = TRUE)
  )
  list(result = res, chosen = chosen, screen = if (statistic == "screen") scr else NULL,
       condition = scr$condition)
}
