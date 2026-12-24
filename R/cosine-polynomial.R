## For a block of n, z = exp(2*pi*i/q) with q = 4*(n+1).
## Twice a cosine score is z^k + z^(-k) for k twice the midrank.
## Keep rational coefficients in increasing powers of z, starting at 0.
## Two polynomials agree at z exactly when they have the same remainder
## on division by the cyclotomic polynomial Phi_q.

riposte_poly_trim <- function(x) {
  last <- max(1L, which(x != 0))
  x[seq_len(last)]
}

riposte_poly_add <- function(x, y) {
  if (length(y) > length(x)) { return(riposte_poly_add(y, x)) }
  i <- seq_along(y)
  x[i] <- x[i] + y
  riposte_poly_trim(x)
}

riposte_poly_multiply <- function(x, y) {
  if (length(y) > length(x)) { return(riposte_poly_multiply(y, x)) }
  out <- gmp::as.bigq(rep(0, length(x) + length(y) - 1))
  for (j in which(y != 0)) {
    i <- seq_along(x) + (j - 1L)
    out[i] <- out[i] + x * y[j]
  }
  riposte_poly_trim(out)
}

riposte_poly_divide <- function(x, y) {
  degree <- length(y) - 1L
  if (degree == 0L) {
    return(list(quotient = x / y, remainder = gmp::as.bigq(0)))
  }
  quotient <- gmp::as.bigq(rep(0, max(1L, length(x) - degree)))
  while (length(x) > degree) {
    j <- length(x) - degree
    term <- x[length(x)] / y[length(y)]
    quotient[j] <- term
    i <- j:length(x)
    x[i] <- x[i] - term * y
    x <- riposte_poly_trim(x)
  }
  list(quotient = quotient, remainder = x)
}

## Starting with Phi_1 = z - 1, adjoining a prime factor p replaces
## z by z^p. If p is new, remove the old roots by dividing by Phi_old.
riposte_cosine_modulus <- function(q) {
  value <- gmp::as.bigq(c(-1, 1))
  order <- 1
  for (p in as.numeric(gmp::factorize(q))) {
    indices <- 1 + (seq_along(value) - 1) * p
    next_value <- gmp::as.bigq(rep(0, max(indices)))
    next_value[indices] <- value
    if (order %% p != 0) {
      next_value <- riposte_poly_divide(next_value, value)$quotient
    }
    value <- next_value
    order <- order * p
  }
  value
}

## The block variance is nonzero at z. Extended Euclidean division
## gives a polynomial u with u*H = 1 modulo Phi_q. We need it only once
## per block, regardless of the number of assignments.
riposte_cosine_inverse <- function(H, modulus) {
  a <- modulus
  b <- H
  u <- gmp::as.bigq(0)
  v <- gmp::as.bigq(1)
  while (length(b) > 1L) {
    step <- riposte_poly_divide(a, b)
    next_v <- riposte_poly_add(u, -riposte_poly_multiply(step$quotient, v))
    a <- b
    b <- step$remainder
    u <- v
    v <- next_v
  }
  if (b == 0) { stop("Cannot invert a zero cosine variance.", call. = FALSE) }
  v / b
}

## Return a function of the selected units. Cache each distinct selection
## of ranks because many assignments can share the same block contribution.
riposte_cosine_term <- function(b, modulus) {
  n <- b$n
  m <- b$m
  q <- 4 * (n + 1)
  reduce <- function(x) { riposte_poly_divide(x, modulus)$remainder }
  square <- function(x) { reduce(riposte_poly_multiply(x, x)) }
  score_sum <- function(k) {
    powers <- c(k, -k) %% q
    reduce(riposte_poly_trim(gmp::as.bigq(tabulate(1 + powers, nbins = q))))
  }
  if (anyDuplicated(b$k)) {
    S <- score_sum(b$k)
    ## (z^k + z^(-k))^2 = 2 + z^(2k) + z^(-2k).
    squares <- riposte_poly_add(score_sum(2 * b$k), gmp::as.bigq(2 * n))
    H <- riposte_poly_add(n * squares, -square(S))
  } else {
    ## With distinct ranks the mean cosine is zero and the squared
    ## cosines sum to (n-1)/2. The doubled scores have four times that sum.
    S <- gmp::as.bigq(0)
    H <- gmp::as.bigq(2 * n) * (n - 1)
  }
  weight <- riposte_cosine_inverse(H, modulus) * (n - 1) / m / (n - m)
  cache <- new.env(parent = emptyenv())
  compute <- function(ranks) {
    A <- riposte_poly_add(n * score_sum(ranks), -m * S)
    reduce(riposte_poly_multiply(weight, square(A)))
  }
  function(ranks) {
    # R limits environment names to 10000 bytes. Long selections still
    # give the same contribution without storing it for reuse.
    key <- paste(ranks, collapse = ",")
    if (nchar(key, type = "bytes") > 10000L) { return(compute(ranks)) }
    if (is.null(cache[[key]])) { cache[[key]] <- compute(ranks) }
    cache[[key]]
  }
}
