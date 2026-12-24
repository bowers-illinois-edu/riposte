## exact-sums.R --- treated sums and their order without rounding.
##
## THE POINT. A randomization p-value counts the assignments whose statistic is
## greater than the observed one and those whose statistic equals it. R rounds
## when it adds, so sums equal in the data can differ in R and sums a cent
## apart can look equal beside a large total. Following our CMRSS fork of
## RIQITE (Jake, 2026-12-14), riposte adds without rounding instead of
## tolerating the rounding.
##
## HOW. Put a representation's exact scores over one denominator; the
## numerators are whole numbers. Split each numerator into pieces below 2^26.
## A sum of n such pieces is a whole number below n 2^26, which R stores and
## adds without rounding for n below 2^27, in any order and under any linear
## algebra library. So crossprod() of the assignments with each column of
## pieces is exact, and the pieces put back together are the exact sums. (The
## scientific computing review of 2026-12-14 proposed and ran this.)

## the least common multiple of a bigz vector
riposte_exact_lcm <- function(d) {
  d <- gmp::as.bigz(unique(as.character(d)))
  out <- gmp::as.bigz(1)
  for (i in seq_along(d)) { out <- gmp::lcm.bigz(out, d[i]) }
  out
}

## Whole numbers in pieces: a matrix with one row per number whose column j
## counts multiples of 2^(26 (j - 1)), with the number's sign. Numbers with many
## pieces are halved and each half split in turn. Dividing off one piece at a
## time took most of the time when the numbers had 184 pieces.
riposte_exact_split <- function(whole) {
  negative <- as.logical(whole < 0)
  size <- abs(whole)
  ## how many pieces the largest number needs
  n_pieces <- max(1L, ceiling(gmp::sizeinbase(max(size), 2L) / 26))
  halve <- function(v, k) {
    if (k == 1L) { return(matrix(as.numeric(v), ncol = 1L)) }
    low <- k %/% 2L
    cut <- gmp::as.bigz(2)^(26 * low)
    cbind(halve(v %% cut, low), halve(v %/% cut, k - low))
  }
  pieces <- halve(size, n_pieces)
  pieces[negative, ] <- -pieces[negative, ]
  pieces
}

## One exact score over its common denominator `den`, its numerators in pieces
riposte_exact_pieces <- function(s) {
  den <- riposte_exact_lcm(gmp::denominator(s))
  list(den = den, pieces = riposte_exact_split(gmp::numerator(s * den)))
}

## The exact sums from the sums of the pieces (one row per assignment, one
## column per piece)
riposte_exact_assemble <- function(piece_sums, den) {
  ## put halves together, as riposte_exact_split() takes them apart
  join <- function(from, k) {
    if (k == 1L) { return(gmp::as.bigz(unname(piece_sums[, from]))) }
    low <- k %/% 2L
    join(from, low) + join(from + low, k - low) * gmp::as.bigz(2)^(26 * low)
  }
  list(num = join(1L, ncol(piece_sums)), den = den)
}

#' Exact treated sums of one score at every assignment
#'
#' @param s exact scores (`bigq`), one per unit.
#' @param draws 0/1 assignment matrix, one column per assignment.
#' @return a list with `num` (a `bigz` vector, one per assignment) and `den` (a
#'   positive `bigz`): the treated sum at assignment g is `num[g] / den`.
#' @keywords internal
#' @noRd
riposte_exact_sums <- function(s, draws) {
  p <- riposte_exact_pieces(s)
  ## exact: every partial sum is a whole number below nrow(draws) * 2^26
  riposte_exact_assemble(crossprod(draws, p$pieces), p$den)
}

#' Exact treated sums of several scores, over the design and within blocks
#'
#' Every sum comes from one pass over the assignments, which are drawn a batch
#' at a time (riposte_over_draws()). For block cosines we retain the assignment
#' bits to resolve possible ties across batches.
#'
#' @param scores list of exact centred scores, summed over the design.
#' @param cosine_order use only the order and ties of block cosine totals.
#' @param block_scores list of exact centred scores, summed within each block.
#' @param z observed 0/1 treatment vector.
#' @param block factor of block labels.
#' @param nresample,draws as in riposte_over_draws().
#' @return a list with `sums`, one `riposte_exact_sums()` result per score, and
#'   `block_sums`, one list per block score holding a result per block.
#'   A built-in block cosine instead holds the resolved total for each draw
#'   or an integer preserving its order when `cosine_order` is true.
#' @keywords internal
#' @noRd
riposte_exact_design_sums <- function(scores, z, block, nresample, draws = NULL,
                                      block_scores = NULL, cosine_order = FALSE) {
  whole <- lapply(scores, riposte_exact_pieces)
  cosine <- attr(block_scores, "cosine", exact = TRUE)
  if (!is.null(cosine)) {
    collect <- riposte_cosine_collector(cosine$centered, z, block, cosine_order)
    block_scores <- block_scores[!names(block_scores) %in% cosine$names]
  }
  within <- lapply(block_scores, riposte_exact_pieces)
  blocks <- split(seq_along(z), block)
  all_pieces <- do.call(cbind, unname(lapply(whole, `[[`, "pieces")))
  rows <- riposte_over_draws(z, block, nresample, function(G) {
    if (!is.null(cosine)) { collect(G) }
    by_block <- lapply(within, function(p) {
      do.call(cbind, lapply(unname(blocks), function(ix) {
        crossprod(G[ix, , drop = FALSE], p$pieces[ix, , drop = FALSE])
      }))
    })
    over_design <- if (!is.null(all_pieces)) { list(crossprod(G, all_pieces)) }
    do.call(cbind, unname(c(over_design, by_block)))
  }, draws = draws)
  ## take the next k columns of `rows`, in the order they were bound
  used <- 0L
  take <- function(p) {
    k <- ncol(p$pieces)
    out <- riposte_exact_assemble(rows[, used + seq_len(k), drop = FALSE], p$den)
    used <<- used + k
    out
  }
  sums <- lapply(whole, take)
  block_sums <- lapply(within, function(p) { lapply(blocks, function(ix) { take(p) }) })
  if (!is.null(cosine)) {
    total <- structure(collect(), class = "riposte_cosine_total")
    block_sums[cosine$names] <- list(total)
  }
  list(sums = sums, block_sums = block_sums)
}

## For each entry of a bigz vector, the number of entries greater than it and
## the number equal to it (itself included), by exact comparison. The entries
## are shifted to be nonnegative and written as digit strings of one width,
## which sort in the order of the numbers.
riposte_exact_counts <- function(v) {
  n <- length(v)
  key <- as.character(v + max(abs(v)))
  key <- paste0(strrep("0", max(nchar(key)) - nchar(key)), key)
  ord <- order(key, method = "radix")
  runs <- rle(key[ord])
  group <- rep(seq_along(runs$lengths), runs$lengths)
  more <- numeric(n)
  same <- numeric(n)
  more[ord] <- (n - cumsum(runs$lengths))[group]
  same[ord] <- runs$lengths[group]
  list(more = more, same = same)
}

## mid-p or randomization p-values from exact whole-number statistics, large
## values extreme
riposte_exact_p <- function(v, rule = "midp") {
  counts <- riposte_exact_counts(v)
  n <- length(v)
  if (rule == "midp") { (counts$more + 0.5 * counts$same) / n } else { (counts$more + counts$same) / n }
}

## The same for a list of treated sums: one row per assignment, one column per sum
riposte_exact_sum_p <- function(sums, alternative = "two.sided", rule = "midp") {
  P <- lapply(sums, function(s) {
    ## the denominator is positive, so the numerators order the sums
    oriented <- switch(alternative, two.sided = abs(s$num), greater = s$num, less = -s$num)
    riposte_exact_p(oriented, rule)
  })
  ## A score named deparse.level would otherwise supply an argument
  ## to cbind() instead of contributing a column of p-values.
  if (!length(P)) { return(NULL) }
  values <- do.call(cbind, unname(P))
  colnames(values) <- names(P)
  values
}

#' Exact mid-p or randomization p-values of every treated sum
#'
#' @param y outcomes.
#' @param block factor of block labels.
#' @param draws 0/1 assignment matrix, one column per assignment, the observed
#'   one first.
#' @param representations named list of representation functions.
#' @param alternative `"two.sided"`, `"greater"`, or `"less"`.
#' @param rule `"midp"` or `"randomization"`.
#' @param decimals as in `riposte_exact_outcomes()`.
#' @return a matrix with one row per assignment and one named column per
#'   representation.
#' @keywords internal
#' @noRd
riposte_exact_pvalues <- function(y, block, draws, representations = riposte_reps_default(),
                                  alternative = c("two.sided", "greater", "less"),
                                  rule = c("midp", "randomization"), decimals = NULL) {
  alternative <- match.arg(alternative)
  rule <- match.arg(rule)
  yq <- riposte_exact_outcomes(y, decimals)$value
  scores <- riposte_exact_scores(yq, as.numeric(y), block, representations)
  riposte_exact_sum_p(lapply(scores, riposte_exact_sums, draws = draws), alternative, rule)
}
