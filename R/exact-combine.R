## exact-combine.R --- the max, the block statistic, and the Cauchy average,
## compared across assignments without a tolerance.
##
## THE POINT. Each combination's p-value is the share of assignments whose
## statistic is at least the observed one. The max and the block statistic are
## built from squared treated sums divided by their null variances, which are
## fractions, so riposte compares them exactly (exact-sums.R). The Cauchy average
## is built from tangents, which are not fractions. Its section below says how
## riposte decides that two averages are equal.

## the share of assignments whose whole-number value is at least the first one's
riposte_exact_upper_p <- function(num) {
  sum(as.logical(num >= num[1L])) / length(num)
}

## exact fractions num / den, as the numbers R stores. Equal fractions give the
## same number.
riposte_exact_double <- function(num, den) {
  as.numeric(gmp::as.bigq(num, den))
}

## one entry of an exact matrix, without the matrix attribute gmp leaves on it
riposte_exact_entry <- function(M, i, j) {
  x <- M[i, j]
  attr(x, "nrow") <- NULL
  x
}

## Each treated sum squared and divided by its null variance, at every
## assignment, with every representation over one common denominator so that the
## whole numbers `num[[k]]` compare across representations as well as across
## assignments. For a one-sided test the square keeps the sign of the departure
## in the direction tested. A sum with no variance is left out.
riposte_exact_squares <- function(sums, Sigma, alternative = "two.sided") {
  varies <- vapply(seq_along(sums), function(k) { as.logical(Sigma[k, k] > 0) }, logical(1))
  positions <- which(varies)
  weights <- lapply(positions, function(k) {
    1 / (riposte_exact_entry(Sigma, k, k) * gmp::as.bigq(sums[[k]]$den)^2)
  })
  den <- riposte_exact_lcm(do.call(c, lapply(weights, gmp::denominator)))
  num <- Map(function(k, w) {
    s <- switch(alternative, two.sided = sums[[k]]$num, greater = sums[[k]]$num,
                less = -sums[[k]]$num)
    sq <- s * s * gmp::numerator(w * den)
    if (alternative != "two.sided") {
      below <- as.logical(s < 0)
      sq[below] <- -sq[below]
    }
    sq
  }, positions, weights)
  list(num = num, den = den, positions = positions)
}

## The largest standardized sum at every assignment, as its signed square.
## `which` is the first representation listed that attains the observed maximum.
riposte_exact_max <- function(sums, Sigma, alternative = "two.sided") {
  sq <- riposte_exact_squares(sums, Sigma, alternative)
  largest <- sq$num[[1L]]
  which <- sq$positions[1L]
  for (i in seq_along(sq$num)[-1L]) {
    above <- as.logical(sq$num[[i]] > largest)
    if (above[1L]) { which <- sq$positions[i] }
    largest[above] <- sq$num[[i]][above]
  }
  first <- riposte_exact_double(largest[1L], sq$den)
  ## R can store a departure even when its square rounds to zero.
  ## Multiplying the exact square by 2^1200 brings even (2^-1074)^2
  ## into the normal range. Undo the scaling after taking the root.
  scale <- 1
  if (abs(first) < .Machine$double.xmin && largest[1L] != 0) {
    scale <- 2^600
    first <- riposte_exact_double(largest[1L] * gmp::as.bigz(scale)^2, sq$den)
  }
  statistic <- sign(first) * sqrt(abs(first)) / scale
  list(statistic = statistic, p.value = riposte_exact_upper_p(largest),
       which = names(sums)[which])
}

## The block statistic at every assignment: each block's treated sum squared over
## its null variance, added over the blocks whose variance is positive (Section
## 4.7 of the paper; the paper's member_square_then_sum()). `df`, the number of
## blocks in the sum, is the degrees of freedom of the chi-square reference.
## `block_sums` holds one riposte_exact_sums() result per block and `score` the
## exact centred score they came from.
riposte_exact_block_stat <- function(block_sums, score, block, z) {
  blocks <- split(seq_along(z), block)
  variance <- lapply(blocks, function(ix) {
    riposte_exact_entry(riposte_exact_cov(list(score[ix]), rep(1, length(ix)), z[ix]), 1L, 1L)
  })
  used <- which(vapply(variance, function(v) { as.logical(v > 0) }, logical(1)))
  weights <- lapply(used, function(b) {
    1 / (variance[[b]] * gmp::as.bigq(block_sums[[b]]$den)^2)
  })
  den <- riposte_exact_lcm(do.call(c, unname(lapply(weights, gmp::denominator))))
  num <- gmp::as.bigz(rep(0, length(block_sums[[1L]]$num)))
  for (i in seq_along(used)) {
    num <- num + block_sums[[used[i]]]$num^2 * gmp::numerator(weights[[i]] * den)
  }
  list(num = num, den = den, df = length(used))
}

## ---- the Cauchy average ----------------------------------------------------
##
## With N assignments every mid-p value is M / (2N) for a whole number M, and its
## Cauchy term tan((0.5 - p) pi) is cot(pi M / (2N)). The terms of p and 1 - p are
## negatives of each other, so riposte cancels them as whole numbers before it
## adds. It computes the average once for each distinct set of mid-p values and
## copies it to every assignment with that set.
##
## Different sets can have the same average: the terms of 0.1 and 0.6 add to twice
## the term of 0.2. R's rounding would separate two such averages, and in one
## design of 8 units that moved a p-value from 0.829 to 0.257 (review of
## 2026-12-15). So when R's average agrees with the observed one to 11 digits,
## riposte computes both to 60 digits and counts them as equal if they agree to
## 50 (Jake's decision of 2026-12-15). Nobody has proved that two different
## averages never agree to 50 digits.

## cot(pi * M / twice) for whole numbers 0 < M <= twice / 2, times 10^digits, as
## whole numbers (gmp), from the Taylor series of the sine and the cosine
riposte_cot_digits <- function(M, twice, digits = 80L) {
  scale <- gmp::as.bigz(10)^digits
  pi_100 <- gmp::as.bigz(paste0("314159265358979323846264338327950288419716939937510",
                                "5820974944592307816406286208998628034825342117067"))
  x <- (pi_100 * gmp::as.bigz(M)) %/% (gmp::as.bigz(twice) * gmp::as.bigz(10)^(99L - digits))
  x2 <- x * x
  ## terms alternate in sign: the even ones belong to the cosine, the odd to the sine
  term <- gmp::as.bigz(rep(1, length(M))) * scale
  cosine <- term
  sine <- gmp::as.bigz(rep(0, length(M)))
  k <- 0L
  odd <- x
  sign <- 1L
  while (any(as.logical(term > 0)) || any(as.logical(odd > 0))) {
    sine <- sine + sign * odd
    sign <- -sign
    term <- (term * x2) %/% (scale * scale * (k + 1L) * (k + 2L))
    cosine <- cosine + sign * term
    odd <- (odd * x2) %/% (scale * scale * (k + 2L) * (k + 3L))
    k <- k + 2L
  }
  (cosine * scale) %/% sine
}

#' The Cauchy average of mid-p values, observed assignment against the others
#'
#' @param P matrix of mid-p values, one row per assignment with the observed one
#'   first and one column per statistic combined. Each column's values are mid-p
#'   values among the rows of `P`.
#' @return a list with `statistic`, the observed average of
#'   tan((0.5 - p) pi), and `p.value`, the share of assignments whose average is
#'   at least the observed one.
#' @keywords internal
#' @noRd
riposte_exact_cauchy <- function(P) {
  N <- nrow(P)
  K <- ncol(P)
  ## N - M: positive when the mid-p value is below 1/2, zero at 1/2
  side <- N - round(2 * N * P)
  ## Sort each row by the size of its entries and cancel opposite pairs. Adding up
  ## the signs of each size leaves, for each size, how many terms remain.
  size <- abs(side)
  ord <- order(rep(seq_len(N), K), as.vector(size))
  size <- matrix(as.vector(size)[ord], N, K, byrow = TRUE)
  signs <- matrix(sign(as.vector(side))[ord], N, K, byrow = TRUE)
  for (j in seq_len(K)[-1L]) {
    same <- size[, j] == size[, j - 1L]
    signs[same, j] <- signs[same, j] + signs[same, j - 1L]
    signs[same, j - 1L] <- 0
  }
  size[signs == 0] <- 0
  ## one row for each distinct set of remaining terms. Cancelled terms leave
  ## zeros in different columns, so sort those to the front first.
  ord <- order(rep(seq_len(N), K), as.vector(size))
  size <- matrix(as.vector(size)[ord], N, K, byrow = TRUE)
  signs <- matrix(as.vector(signs)[ord], N, K, byrow = TRUE)
  key <- do.call(paste, as.data.frame(cbind(size, signs)))
  set <- match(key, unique(key))
  first <- match(unique(key), key)
  size <- size[first, , drop = FALSE]
  signs <- signs[first, , drop = FALSE]
  terms <- signs / tan((N - size) / (2 * N) * pi)
  average <- rowSums(terms) / K
  at_least <- average >= average[1L]                     # set 1 is the observed one's
  ## sets whose average R's rounding could have put on the wrong side
  largest <- pmax(1, apply(abs(terms), 1, max), max(abs(terms[1L, ])))
  near <- setdiff(which(abs(average - average[1L]) < 1e-11 * largest), 1L)
  if (length(near) > 0L) {
    sizes <- unique(as.vector(size[c(1L, near), ]))
    sizes <- sizes[sizes > 0]
    cots <- riposte_cot_digits(N - sizes, 2 * N)
    total <- function(i) {
      used <- which(size[i, ] > 0)
      if (length(used) == 0L) { return(gmp::as.bigz(0)) }
      sum(cots[match(size[i, used], sizes)] * gmp::as.bigz(signs[i, used]))
    }
    observed <- total(1L)
    for (i in near) {
      ## the totals are in units of 10^-80; agreeing to 50 digits means differing
      ## by less than 10^-50 of the largest term
      room <- gmp::as.bigz(10)^30 * gmp::as.bigz(ceiling(largest[i]))
      at_least[i] <- as.logical(total(i) >= observed - room)
    }
  }
  list(statistic = average[1L], p.value = mean(at_least[set]))
}
