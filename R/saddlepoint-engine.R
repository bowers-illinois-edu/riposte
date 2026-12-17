# Only the optional saddlepoint engine needs fastRI. Both combinations
# must point to a revision that provides the renamed package.
riposte_require_fastRI <- function() {
  if (!requireNamespace("fastRI", quietly = TRUE) ||
      package_version(getNamespaceVersion("fastRI")) < "0.0.0.9007") {
    stop('engine = "saddlepoint" requires fastRI 0.0.0.9007 or later. Install it with\n',
         '  remotes::install_github("bowers-illinois-edu/fastRI@b3fba6da2dac429761b731db021bbe87dc6872e9")',
         call. = FALSE)
  }
}

#' Draws-free Cauchy combination via the fastRI saddlepoint
#'
#' Computes the unadjusted Cauchy (ACAT) combination without re-randomizing: each
#' representation's two-sided within-block permutation p-value is the fastRI
#' saddlepoint p-value, and the Liu-Xie analytic standard-Cauchy tail combines
#' them. Requires the `fastRI` package.
#'
#' @param scores within-block-centred score matrix (units x representations).
#' @param z 0/1 treatment vector.
#' @param block block factor.
#' @param alternative `"two.sided"`, `"greater"`, or `"less"`, passed to
#'   `fastRI::fastperm_spa_linear()`.
#' @return a list with the ACAT `statistic`, its analytic `p.value`, and
#'   `component_p` (each representation's saddlepoint p-value).
#' @keywords internal
#' @noRd
riposte_cauchy_spa <- function(scores, z, block, alternative = "two.sided") {
  riposte_require_fastRI()
  scores <- as.matrix(scores)

  # fastRI retains the original function names.
  p <- vapply(seq_len(ncol(scores)), function(j) {
    fastRI::fastperm_spa_linear(scores[, j], z, block,
                                alternative = alternative)$p.value
  }, numeric(1))
  names(p) <- colnames(scores)

  ## Liu-Xie analytic Cauchy combination: the ACAT statistic is the mean of the
  ## pole-aware Cauchy transforms, and its tail is approximated by a standard
  ## Cauchy, so the combined p-value is 0.5 - atan(T)/pi -- no permutation.
  Tc <- mean(riposte_acat_term(p))
  list(statistic = unname(Tc), p.value = 0.5 - atan(Tc) / pi, component_p = p)
}

#' Draws-free quadratic (omnibus) combination via the fastRI saddlepoint
#'
#' Computes the Hansen-Bowers omnibus quadratic
#' `Q = (T - mu)' Sigma^{-1} (T - mu)` without re-randomizing: `T` is the vector of
#' within-block treated-score sums, `mu` and `Sigma` are its exact permutation mean
#' and covariance, and the within-block permutation tail of `Q` is fastRI's
#' multivariate saddlepoint (M2), which carries the true skewness and higher
#' cumulants of the permutation law.
#'
#' @param scores within-block-centred score matrix (units x representations). `Q` is
#'   invariant to within-block centring, so this is the same `Q` as the permutation
#'   quadratic's.
#' @param z 0/1 treatment vector.
#' @param block block factor.
#' @param metric `"cov"` (the exact permutation covariance of `T`, the Hansen-Bowers
#'   omnibus) or a symmetric positive-definite matrix. The screen passes its shrunk,
#'   well-conditioned covariance here to regularize a rank-deficient metric.
#' @return a list with the omnibus `statistic` (`Q`), its saddlepoint `p.value`
#'   (Lugannani-Rice), and the metric `rank` (the chi-square degrees of freedom).
#' @keywords internal
#' @noRd
riposte_quadratic_spa <- function(scores, z, block, metric = "cov") {
  riposte_require_fastRI()
  scores <- as.matrix(scores)

  ## metric = "cov" makes fastRI use the exact permutation covariance of T, so Q
  ## is the Hansen-Bowers omnibus -- identical to the permutation quadratic's Q (a
  ## matrix metric, e.g. the screen's shrunk Sigma, regularizes a rank-deficient
  ## set). M2 inverts the exact permutation CGF of Q; its tensor Gauss-Hermite grid
  ## is feasible only for a few representations, so a high-rank set errors -- re-raise
  ## that one with the riposte-level way out, but let other errors pass through.
  res <- tryCatch(
    fastRI::fastperm_spa_quadratic(scores, z, block, metric = metric,
                                  method = "saddlepoint"),
    error = function(e) {
      msg <- conditionMessage(e)
      if (grepl("tensor|nodes|sparse-grid|representations", msg)) {
        stop("the quadratic saddlepoint uses a tensor grid feasible only for a few ",
             "representations (", msg, "). Use engine = \"permute\" (exact for any ",
             "number of representations), or supply fewer representations.",
             call. = FALSE)
      }
      stop(e)
    })
  list(statistic = res$statistic, p.value = res$p.value, rank = res$rank)
}
