## clusters.R --- cluster-randomized designs by collapsing to the cluster level.
##
## THE POINT. Under cluster randomization, treatment is assigned to whole
## clusters, so the randomization is over CLUSTER-level assignments and the
## effective sample size is the number of clusters, not units. A cluster-
## randomized test of the sharp null is therefore exactly a block-randomized test
## whose sampling units are the clusters: collapse each cluster to a summary
## outcome (its mean by default) and summary covariates (cluster means), map each
## cluster to its block, and run the same machinery riposte uses for blocks. The
## permutation then draws cluster assignments within blocks, the closed-form
## moments are exact at the cluster level, and covariance-adjustment folds fall at
## the cluster level automatically (the learner fits on control CLUSTERS).
##
## This reduction is exact for the sharp null at ANY number of clusters -- the
## permutation reference is the true cluster randomization. (The few-cluster
## variance for ATE/Neyman estimation is a separate, open problem handled by
## propertee, not by this Fisher test.)
##
## Two design facts the collapse must enforce: treatment is constant within a
## cluster (that is what "cluster-randomized" means), and clusters nest within
## blocks (a cluster cannot straddle two blocks). Both are validated, with a clear
## error naming the offending cluster.

#' Resolve a cluster specification to a vector of cluster labels
#'
#' @param clusters a vector of cluster labels (length matching the data) or a
#'   single column name in `data`.
#' @param data the data frame.
#' @param n the number of units (for a length check).
#' @return a vector of cluster labels, length `n`.
#' @keywords internal
#' @noRd
riposte_resolve_clusters <- function(clusters, data, n) {
  cl <- if (length(clusters) == 1L && is.character(clusters) &&
            clusters %in% names(data)) data[[clusters]] else clusters
  if (length(cl) != n)
    stop("cluster length does not match the data.", call. = FALSE)
  if (anyNA(cl))
    stop(sprintf("cluster has %d missing value(s); remove or impute them before testing.",
                 sum(is.na(cl))), call. = FALSE)
  cl
}

#' Collapse a unit-level design to the cluster level
#'
#' Aggregates the outcome (by `agg`, the cluster mean by default) and the
#' covariates (cluster means) to one row per cluster, carrying each cluster's
#' (constant) treatment and (unique) block. Validates that treatment is constant
#' within each cluster and that clusters nest within blocks.
#'
#' @param y,z,block unit-level outcome, 0/1 treatment, and block factor.
#' @param cluster unit-level cluster labels.
#' @param X optional unit-level covariate matrix (collapsed by cluster mean).
#' @param agg outcome aggregation function (default [mean()]).
#' @return a list with cluster-level `y`, `z`, `block`, `X` (or `NULL`), the
#'   `cluster` factor, `n_clusters`, and `n_units`.
#' @keywords internal
#' @noRd
riposte_collapse_clusters <- function(y, z, block, cluster, X = NULL, agg = mean,
                                      yq = NULL) {
  # Drop only unobserved schools. Refactoring inside split() can
  # omit a school whose label is an explicit NA level.
  cluster <- droplevels(riposte_design_factor(cluster))
  block <- riposte_design_factor(block)
  idx <- split(seq_along(cluster), cluster)

  # Check membership by position, including a school with an empty name.
  for (g in seq_along(idx)) {
    i <- idx[[g]]
    if (length(unique(z[i])) > 1L) {
      stop(sprintf("treatment varies within cluster '%s'; cluster-randomized treatment must be constant within a cluster.",
                   names(idx)[g]), call. = FALSE)
    }
    if (length(unique(block[i])) > 1L) {
      stop(sprintf("cluster '%s' spans more than one block; clusters must nest within blocks.",
                   names(idx)[g]), call. = FALSE)
    }
  }

  yg <- unname(vapply(idx, function(i) agg(y[i]), numeric(1)))
  ## The exact outcome of each cluster. The outcomes recorded are the units', so
  ## a cluster mean is the exact mean of their decimals: the mean of three
  ## outcomes, such as 1/3, is no decimal itself. riposte cannot compute a user's
  ## own `agg` exactly and reads its result as a decimal.
  yqg <- NULL
  if (!is.null(yq)) {
    if (identical(agg, mean)) {
      yqg <- do.call(c, unname(lapply(idx, function(i) { sum(yq[i]) / length(i) })))
      ## R rounds when it averages; clusters with equal means get the same number
      yg <- yg[match(as.character(yqg), as.character(yqg))]
    } else {
      read <- riposte_exact_outcomes(yg)
      yqg <- read$value
      yg <- read$stored
    }
  }
  zg <- vapply(idx, function(i) z[i][1], numeric(1))
  # Keep the previous alphabetical order of district labels for seeded
  # draws. The parser has already rejected genuinely missing codes.
  first <- vapply(idx, function(i) { i[1L] }, integer(1))
  bg <- factor(as.character(block[first]), exclude = NULL)
  names(bg) <- names(idx)
  Xg <- if (!is.null(X))
    do.call(rbind, lapply(idx, function(i) colMeans(X[i, , drop = FALSE]))) else NULL

  list(y = yg, yq = yqg, z = unname(zg), block = bg, X = Xg,
       cluster = factor(names(idx), exclude = NULL), n_clusters = length(idx), n_units = length(cluster))
}
