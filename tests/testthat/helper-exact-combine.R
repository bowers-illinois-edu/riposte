## helper-exact-combine.R --- exact p-values of the combined statistics, for
## test-exact-combinations.R.
##
## Each function here computes a combined statistic from its definition in
## exact fractions (gmp), from the scores of helper-exact.R, and counts the
## assignments at which it is at least as large as at the observed one. The
## observed assignment is the first column of G. None of it calls riposte's
## code for scores, p-values, or combinations.
##
## The Cauchy average is the one statistic that is not a fraction, because
## tan() of a fraction of pi is not one. exact_cauchy_p() says how it decides
## which averages are equal.

## The assignments riposte_test(seed = ) uses: the observed one and nresample
## drawn after setting the seed.
draws_for_seed <- function(z, block, nresample, seed) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  riposte_block_draws(z, block, nresample)
}

## Leave out representations constant within every block, as riposte does.
drop_constant <- function(scores) {
  scores[!vapply(scores, function(s) { all(as.logical(s == 0)) }, logical(1))]
}

## sign(x) x^2 for exact fractions: ordered as x is, and free of square roots
signed_square <- function(x) {
  out <- x * x
  negative <- as.logical(x < 0)
  out[negative] <- -out[negative]
  out
}

## An exact matrix or one of its entries as a plain exact vector. gmp keeps the
## number of rows even on one entry, and then refuses to divide a longer vector
## by it.
plain <- function(x) {
  attr(x, "nrow") <- NULL
  x
}

## Each treated sum squared over its null variance, at every assignment, one
## list element per representation. This is the square of the standardized sum.
## For a one-sided test the square keeps the sign of the departure in the
## direction tested.
exact_squares <- function(scores, block, G, alternative = "two.sided") {
  Sigma <- exact_null_cov(scores, block, G[, 1])
  out <- lapply(seq_along(scores), function(k) {
    s <- plain(exact_sums(scores[[k]], G))
    s <- switch(alternative, two.sided = s, greater = s, less = -s)
    sq <- if (alternative == "two.sided") { s * s } else { signed_square(s) }
    sq / plain(Sigma[k, k])
  })
  stats::setNames(out, names(scores))
}

## share of assignments whose value is at least the observed one
share_at_least_first <- function(v) {
  sum(as.logical(v >= v[1])) / length(v)
}

## The max: the largest standardized sum. Returns the p-value, the observed
## statistic, and the representation that attains it (the first listed if
## several do).
exact_max <- function(scores, block, G, alternative = "two.sided") {
  sq <- exact_squares(scores, block, G, alternative)
  largest <- sq[[1]]
  which <- names(sq)[1]
  for (nm in names(sq)[-1]) {
    above <- as.logical(sq[[nm]] > largest)
    if (above[1]) { which <- nm }
    largest[above] <- sq[[nm]][above]
  }
  first <- as.numeric(largest[1])
  list(p.value = share_at_least_first(largest),
       statistic = sign(first) * sqrt(abs(first)), which = which)
}

## The block statistic: in each block the treated sum of the centred score,
## squared and divided by its null variance, added over the blocks whose
## variance is positive.
exact_block_stat <- function(score, block, G) {
  stat <- gmp::as.bigq(rep(0, ncol(G)))
  df <- 0L
  for (ix in split(seq_along(score), block)) {
    v <- plain(exact_null_cov(list(score[ix]), rep(1, length(ix)), G[ix, 1])[1, 1])
    if (v == 0) { next }
    A <- plain(exact_sums(score[ix], G[ix, , drop = FALSE]))
    stat <- stat + A * A / v
    df <- df + 1L
  }
  list(stat = stat, df = df)
}

## The p-value of every statistic the min-p, the Cauchy, and the hybrid can
## combine, at every assignment: one column per representation, then the
## quadratic, then the block statistics of the representations named in
## `blocks`. rule = "asymptotic" gives the logarithm of the normal or chi-square
## tail at each exact value converted to one of R's numbers, so equal exact
## values give equal logarithms.
exact_member_p <- function(scores, block, G, rule = "midp", alternative = "two.sided",
                           quadratic = TRUE, blocks = NULL) {
  q <- if (quadratic) { exact_quadratic(scores, block, G) } else { NULL }
  bs <- lapply(blocks, function(nm) { exact_block_stat(scores[[nm]], block, G) })
  names(bs) <- sprintf("block_%s", blocks)
  if (rule == "asymptotic") {
    tail_of <- function(v, df) {
      stats::pchisq(as.numeric(v), df = df, lower.tail = FALSE, log.p = TRUE)
    }
    one <- function(v) {
      if (alternative == "two.sided") { return(tail_of(v, 1)) }
      x <- as.numeric(v)
      stats::pnorm(sign(x) * sqrt(abs(x)), lower.tail = FALSE, log.p = TRUE)
    }
    P <- vapply(exact_squares(scores, block, G, alternative), one, numeric(ncol(G)))
    if (quadratic) { P <- cbind(P, quadratic = tail_of(q$q, length(q$kept))) }
    for (nm in names(bs)) {
      P <- cbind(P, tail_of(bs[[nm]]$stat, bs[[nm]]$df))
      colnames(P)[ncol(P)] <- nm
    }
    return(P)
  }
  P <- vapply(scores, function(s) {
    exact_pvalues(exact_sums(s, G), alternative, rule)
  }, numeric(ncol(G)))
  if (quadratic) { P <- cbind(P, quadratic = exact_pvalues(q$q, "greater", rule)) }
  for (nm in names(bs)) {
    P <- cbind(P, exact_pvalues(bs[[nm]]$stat, "greater", rule))
    colnames(P)[ncol(P)] <- nm
  }
  P
}

## The min-p's p-value: the share of assignments whose smallest p-value is at
## most the observed smallest. Equal counts give equal numbers in R, so this
## comparison needs no tolerance.
exact_minp_p <- function(P) {
  smallest <- apply(P, 1, min)
  mean(smallest <= smallest[1])
}

## The p-value of the Cauchy average of the mid-p values in each row of P. R
## adds the tangents with rounding, so equal averages can differ in R. The
## function therefore requires a clear gap: every average is either within
## 1e-11 of the observed one, relative to the largest tangent, and counted as
## equal, or more than 1e-8 away. It stops if any average falls between. This is
## a check on each design, not a proof. Different sets of mid-p values can have
## equal averages: tan((0.5 - p) pi) at p = 0.1 and p = 0.6 adds to twice its
## value at p = 0.2. The function counts those as equal.
exact_cauchy_p <- function(P) {
  tangents <- tan((0.5 - P) * pi)
  average <- rowMeans(tangents)
  distance <- abs(average - average[1]) / max(1, abs(tangents[1, ]))
  stopifnot(all(distance < 1e-11 | distance > 1e-8))
  list(p.value = mean(average > average[1] | distance < 1e-11), statistic = average[1])
}

## ---- the designs, and riposte_test() on them ----------------------------

combo_design <- function(kind, seed, B = 2L, nb = 8L) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  n <- B * nb
  y <- switch(kind,
              gift = c(1e9, round(rlnorm(n - 1, log(50), 1), 2)),
              small = round(rnorm(n), 2) / 1e7,
              tenths = rpois(n, 3) / 10)
  z <- unlist(lapply(seq_len(B), function(b) { sample(rep(0:1, nb / 2)) }))
  data.frame(y = y, z = z, b = factor(rep(seq_len(B), each = nb)))
}

n_draws <- 299L

## riposte_test() on a design, with the seed that draws_for_seed() uses
run_combo <- function(d, ...) {
  riposte_test(y ~ z | b, d, nresample = n_draws, seed = 3, ...)
}

## the exact scores and the assignments of a design
exact_parts <- function(d) {
  list(scores = drop_constant(exact_scores_all(exact_read15(d$y), d$b)),
       G = draws_for_seed(d$z, d$b, n_draws, 3))
}
