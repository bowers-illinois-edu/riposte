#' Draws-free Cauchy combination via the fastRI saddlepoint
#'
#' Computes the unadjusted Cauchy combination using the linear permutation
#' p-values from fastRI and the Liu-Xie analytic standard-Cauchy tail.
#'
#' @param scores centred scores, used when `original` is `NULL`.
#' @param original retained scores before centring.
#' @param z 0/1 treatment vector.
#' @param block block factor.
#' @param alternative `"two.sided"`, `"greater"`, or `"less"`, passed to
#'   `fastRI::fastperm_spa_linear()`.
#' @return a list with the ACAT `statistic`, its analytic `p.value`, and
#'   `component_p` (each representation's linear test p-value).
#' @keywords internal
#' @noRd
riposte_cauchy_spa <- function(scores, z, block, alternative = "two.sided",
                               original = NULL) {
  riposte_require_fastRI()
  # We pass fastRI the scores before centring whenever the caller
  # supplies them. fastRI before 0.1.1 could round the permutation mean
  # of uncentred scores and miss a tie in the opposite tail (see the
  # 49-unit test). riposte_require_fastRI() stops for fastRI older than
  # 0.2.2, so no version test is needed here.
  use_original <- !is.null(original)
  if (use_original) {
    scores <- original
    groups <- as.factor(block)
    rows <- split(seq_along(groups), groups)
  }
  scores <- as.matrix(scores)

  # Mark each block by the row of its first unit. A block varies
  # if any unit differs from the first. Test exact equality here.
  # An arbitrarily small difference can change a tail probability.
  first <- match(block, block)
  varies <- function(x) {
    first %in% first[x != x[first]]
  }
  randomized <- varies(z)
  p <- vapply(seq_len(ncol(scores)), function(j) {
    x <- scores[, j]
    # A large constant can hide differences between sums. The same
    # block can be constant for one representation and vary for another.
    x[!randomized | !varies(x)] <- 0
    if (use_original) {
      # A varying block can also add a large common offset. Removing it
      # leaves all differences between possible treated sums unchanged.
      offsets <- vapply(rows, function(i) {
        riposte_exact_offset(x[i])
      }, numeric(1), USE.NAMES = FALSE)
      x <- x - offsets[as.integer(groups)]
    }
    fastRI::fastperm_spa_linear(x, z, block, alternative = alternative)$p.value
  }, numeric(1))
  names(p) <- colnames(scores)

  ## Liu-Xie analytic Cauchy combination: the ACAT statistic is the mean of the
  ## pole-aware Cauchy transforms, and its tail is approximated by a standard
  ## Cauchy, so the combined p-value is 0.5 - atan(T)/pi -- no permutation.
  Tc <- mean(riposte_acat_term(p))
  list(statistic = unname(Tc), p.value = 0.5 - atan(Tc) / pi, component_p = p)
}

# By Sterbenz's lemma, subtraction is exact for same-sign scores
# within a factor of two. Use the score closest to zero so that
# the choice is independent of row order. Keep other scores intact.
riposte_exact_offset <- function(x) {
  if (!length(x)) { return(0) }
  lo <- min(x)
  hi <- max(x)
  if (lo > 0 && hi <= 2 * lo) { return(lo) }
  if (hi < 0 && lo >= 2 * hi) { return(hi) }
  0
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
