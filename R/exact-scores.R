## exact-scores.R --- the default representations in exact arithmetic.
##
## THE POINT. Each default representation is a fraction of whole numbers once
## the outcomes are (exact-outcomes.R): the outcome, its mid-rank, a mean of
## absolute differences, a distance to the block's extremes, and Huber's psi,
## whose constants 1.4826 and 1.345 are decimals. Computing the scores exactly
## means two units with equal outcomes get equal scores and two assignments
## with equal treated sums in the data get equal sums. A representation that
## the user supplies is a function riposte cannot read, so its scores are taken
## as R stores them, which are exact fractions too.

# Converting fractions to R numbers preserves order but can hide a
# difference. Check each apparent tie against its first occurrence.
# If a tie is false, use exact midranks. R stores half integers exactly.
riposte_exact_order_key <- function(v) {
  key <- as.numeric(v)
  if (anyDuplicated(key) && any(v != v[match(key, key)])) {
    return(as.numeric(riposte_cosine_midranks(v)))
  }
  key
}

## Mean absolute distance of each exact value to the others in its block, by
## the sorted closed form of riposte_mean_dist(), in exact arithmetic.
riposte_exact_mean_dist <- function(v, ord = order(riposte_exact_order_key(v))) {
  n <- length(v)
  if (n < 2L) {
    return(gmp::as.bigq(rep(0, n)))
  }
  vs <- v[ord]
  csum <- cumsum(vs)
  k <- seq_len(n)
  below <- csum - vs
  above <- csum[n] - csum
  d_sorted <- (vs * (k - 1) - below) + (above - vs * (n - k))
  d <- gmp::as.bigq(rep(0, n))
  d[ord] <- d_sorted / (n - 1)
  d
}

riposte_exact_median <- function(v) {
  n <- length(v)
  # In a matched pair both values enter the median, in either order.
  if (n <= 2L) { return(sum(v) / n) }

  # Distinct absolute deviations can round to the same R number.
  # Check the proposed middle values against the original fractions.
  positions <- unique(c((n + 1L) %/% 2L, n %/% 2L + 1L))
  middle <- order(as.numeric(v))[positions]
  for (i in seq_along(positions)) {
    j <- positions[i]
    x <- v[middle[i]]
    # A tie at position j is valid if fewer than j values are smaller
    # and at least j values are at most x.
    if (sum(v < x) >= j || sum(v <= x) < j) {
      # Only here do we need to order all the exact numerators.
      den <- riposte_exact_lcm(gmp::denominator(v))
      counts <- riposte_exact_counts(gmp::numerator(v * den))
      middle <- order(-counts$more)[positions]
      break
    }
  }
  sum(v[middle]) / length(positions)
}

riposte_exact_abs <- function(v) {
  negative <- as.logical(v < 0)
  v[negative] <- -v[negative]
  v
}

## Huber's psi as riposte_huber() defines it, in exact arithmetic
riposte_exact_huber <- function(v) {
  n <- length(v)
  dev <- v - riposte_exact_median(v)
  absdev <- riposte_exact_abs(dev)
  scale <- gmp::as.bigq(14826, 10000) * riposte_exact_median(absdev)
  if (scale == 0) { scale <- sum(absdev) / n }
  if (scale == 0) {
    return(gmp::as.bigq(rep(0, n)))
  }
  u <- dev / scale
  cap <- gmp::as.bigq(1345, 1000)
  u[as.logical(u > cap)] <- cap
  u[as.logical(u < -cap)] <- -cap
  u
}

## Which default representation a function is, or NA for a user's function.
## riposte_reps_default() builds the raw function anew at each call, so it is
## recognized by its body.
riposte_exact_kind <- function(f) {
  if (identical(f, riposte_rank)) { return("rank") }
  if (identical(f, riposte_mean_dist)) { return("mean_dist") }
  if (identical(f, riposte_mean_rank_dist)) { return("mean_rank_dist") }
  if (identical(f, riposte_max_dist)) { return("max_dist") }
  if (identical(f, riposte_huber)) { return("huber") }
  if (length(formals(f)) == 1L && identical(body(f), as.name(names(formals(f))))) {
    return("raw")
  }
  NA_character_
}

## One block's exact scores for one representation. `v` holds the block's exact
## outcomes and `y` the same outcomes as R stores them, for a user's function.
riposte_exact_block_scores <- function(f, v, y, order_key = riposte_exact_order_key(v)) {
  ## riposte's polynomial rank scores bring their own exact version
  exact <- attr(f, "exact_scores")
  if (!is.null(exact)) { return(exact(v)) }
  kind <- riposte_exact_kind(f)
  if (is.na(kind)) {
    # Only built-in rank scores can use midranks in place of outcomes.
    # A user function may need the magnitudes of the actual observations.
    if (identical(f, riposte_cosine) || isTRUE(attr(f, "riposte_rank_only", exact = TRUE))) {
      y <- order_key
    }
    val <- as.numeric(f(y))
    riposte_exact_check_scores(val, length(y), "a block")
    return(gmp::as.bigq(val))
  }
  rk <- function() { gmp::as.bigq(rank(order_key, ties.method = "average")) }
  switch(kind,
    raw = v,
    rank = rk(),
    mean_dist = riposte_exact_mean_dist(v, order(order_key)),
    mean_rank_dist = riposte_exact_mean_dist(rk()),
    max_dist = {
      ord <- order(order_key)
      up <- v - v[ord[1L]]
      down <- v[ord[length(ord)]] - v
      farther <- as.logical(down > up)
      up[farther] <- down[farther]
      up
    },
    huber = riposte_exact_huber(v))
}

#' Exact within-block-centred scores for every representation
#'
#' @param yq the outcomes as exact fractions (`riposte_exact_outcomes()$value`).
#' @param y the outcomes as R stores them.
#' @param block factor of block labels.
#' @param representations named list of representation functions.
#' @return a named list, one `bigq` vector of centred scores per representation.
#' @keywords internal
#' @noRd
riposte_exact_scores <- function(yq, y, block, representations = riposte_reps_default()) {
  riposte_validate_reps(representations)
  n <- length(y)
  blocks <- split(seq_len(n), block)
  ## once for all representations: gmp reads the whole vector to take a part of it
  outcomes <- lapply(blocks, function(ix) { yq[ix] })
  # Share the ordering across the built-in ranks and distances.
  keys <- lapply(outcomes, riposte_exact_order_key)
  lapply(representations, function(f) {
    whole <- NULL
    if (inherits(f, "riposte_pooled_rep")) {
      ## a representation of the whole design takes every block's outcomes at once
      whole <- if (is.null(attr(f, "pair_scores"))) { f(y, block) } else {
        f(riposte_exact_pair_outcomes(yq, blocks), block)
      }
      riposte_exact_check_scores(whole, n, "the whole design")
      whole <- gmp::as.bigq(whole)
    }
    # An empty name or an explicit NA level identifies a real block,
    # but neither can be used to retrieve a list element by name.
    s <- lapply(seq_along(blocks), function(b) {
      ix <- blocks[[b]]
      sb <- if (is.null(whole)) {
        riposte_exact_block_scores(f, outcomes[[b]], y[ix], keys[[b]])
      } else {
        whole[ix]
      }
      ## centred exactly, so the null mean of every treated sum is exactly 0
      sb - sum(sb) / length(ix)
    })
    ## the blocks' scores one after the other, then back to the order of the units
    do.call(c, s)[order(unlist(blocks, use.names = FALSE))]
  })
}

## The matched-pair representations use the rank of each pair's absolute
## difference and its sign. R computes 0.3 - 0.1 and 0.5 - 0.3 as two different
## numbers, so equal differences could get different ranks. Replace each pair's
## difference by the whole number that has its sign and its place among the
## exact absolute differences; the ranks, ties included, are then exact.
riposte_exact_pair_outcomes <- function(yq, blocks) {
  if (any(lengths(blocks) != 2L)) {
    stop("pair representations need matched pairs: every block must have exactly two units.",
         call. = FALSE)
  }
  first <- vapply(blocks, function(i) { i[1L] }, integer(1))
  second <- vapply(blocks, function(i) { i[2L] }, integer(1))
  d <- yq[first] - yq[second]
  ## over one denominator the differences are whole numbers; counting how many are
  ## no larger than each gives its place, the same for equal differences
  size <- riposte_exact_abs(d)
  whole <- gmp::numerator(size * riposte_exact_lcm(gmp::denominator(size)))
  place <- length(d) + 1 - riposte_exact_counts(whole)$more
  out <- numeric(length(yq))
  out[first] <- place * sign(as.numeric(d))
  out
}

riposte_exact_check_scores <- function(val, n, what) {
  if (length(val) != n || !all(is.finite(val))) {
    stop(sprintf("a representation must return one finite score per unit: it returned %d for %s of %d units.",
                 length(val), what, n), call. = FALSE)
  }
}

## which representations are constant within every block, so that no treated sum
## of theirs varies
riposte_exact_constant <- function(scores) {
  vapply(scores, function(s) { all(as.logical(s == 0)) }, logical(1))
}

# The mean of the recorded outcomes in a cluster can fall on the other
# side of a neighbouring mean when rounded. Rank the fractions themselves.
riposte_cosine_midranks <- function(v) {
  den <- riposte_exact_lcm(gmp::denominator(v))
  counts <- riposte_exact_counts(gmp::numerator(v * den))
  last <- length(v) - counts$more
  gmp::as.bigq(2 * last - counts$same + 1, 2)
}

## the exact scores the re-randomization engine uses; `yq` and `y` are the
## outcomes as exact fractions and as R stores them
riposte_minp_block_exact <- function(yq, y, z, block, representations, spec) {
  funs <- riposte_minp_block_functions(z, block, representations, spec)
  if (is.null(funs)) { return(NULL) }
  # Use the same ranks to check constancy and to compare the totals.
  cosine <- vapply(funs, identical, logical(1), y = riposte_cosine)
  if (any(cosine)) {
    funs[cosine] <- list(structure(riposte_rank, exact_scores = riposte_cosine_midranks))
  }
  scores <- riposte_exact_scores(yq, y, block, funs)
  constant <- riposte_exact_constant(scores)
  riposte_minp_block_dropped(names(scores)[constant])
  if (all(constant)) { return(NULL) }
  scores <- scores[!constant]
  if (any(cosine & !constant)) {
    labels <- names(funs)[cosine & !constant]
    centered <- as.numeric(scores[[labels[1L]]])
    attr(scores, "cosine") <- list(centered = centered, names = labels)
  }
  scores
}
