## Bounds for the built-in block cosine in permutation min-p.
## All endpoints are integers in units of 1/scale. Divisions round outwards.
## We only use bounds to prove an inequality. For equality see cosine-ties.R.

riposte_cosine_ceiling <- function(x, y) {
  (x + y - 1) %/% y
}

## Machin's identity gives pi from two rapidly converging alternating series.
## The error of either partial sum is at most the first omitted term.
riposte_cosine_pi <- function(scale) {
  atan_inverse <- function(q) {
    k <- 1
    power <- gmp::as.bigz(q)
    value <- gmp::as.bigq(0)
    sign <- 1
    while (power * k < scale) {
      value <- value + gmp::as.bigq(sign, power * k)
      power <- power * (q * q)
      k <- k + 2
      sign <- -sign
    }
    value
  }
  estimate <- (16 * atan_inverse(5) - 4 * atan_inverse(239)) * scale
  whole <- gmp::numerator(estimate) %/% gmp::denominator(estimate)
  list(lo = whole - 20, hi = whole + 21)
}

## k is twice the midrank. Reflect into the first quadrant before evaluating
## cos(pi*k/(2*(n+1))). The Taylor terms decrease from the quadratic on.
riposte_cosine_scores <- function(k, n, scale, pi_bounds) {
  turn <- 2 * (n + 1)
  folded <- gmp::as.bigz(pmin(k, turn - k))
  xlo <- (folded * pi_bounds$lo) %/% turn
  xhi <- riposte_cosine_ceiling(folded * pi_bounds$hi, turn)
  lo <- hi <- small <- large <- scale
  degree <- 0
  repeat {
    degree <- degree + 2
    divisor <- scale^2 * degree * (degree - 1)
    small <- (small * xlo^2) %/% divisor
    large <- riposte_cosine_ceiling(large * xhi^2, divisor)
    if (degree %% 4 == 2) {
      lo <- lo - large
      hi <- hi - small
    } else {
      lo <- lo + small
      hi <- hi + large
    }
    if (all(large <= 1)) { break }
  }
  ## The remaining alternating tail has magnitude at most one unit.
  center <- ((lo + hi) %/% 2) * sign(n + 1 - k)
  list(value = center, error = max(hi - lo) + 1)
}

## For integer approximations x to the scaled scores, form
## A = n * sum(treated x) - m * sum(x) and H = n * sum(x^2) - sum(x)^2.
## The standardized square is (n-1)*A^2 / (m*(n-m)*H).
riposte_cosine_prepare <- function(blocks, bits) {
  scale <- gmp::as.bigz(2)^bits
  pi_bounds <- riposte_cosine_pi(scale)
  pieces <- lapply(blocks, function(b) {
    n <- b$n
    m <- b$m
    score <- riposte_cosine_scores(b$k, n, scale, pi_bounds)
    x <- score$value
    error <- score$error
    total <- sum(x)
    H <- n * sum(x^2) - total^2
    ## Each score has magnitude at most scale before approximation.
    ## Both terms of H have error at most n^2*(2*scale+error)*error.
    margin <- 2 * error * (2 * scale + error) * n * n
    if (H <= margin) { return(NULL) }
    list(ix = b$ix, n = n, offset = m * total, radius = 2 * error * n * m,
         center = n * x - total, error = 2 * error * n,
         pieces = riposte_exact_split(x), lo = (H - margin) * m * (n - m),
         hi = (H + margin) * m * (n - m))
  })
  if (any(vapply(pieces, is.null, logical(1)))) {
    return(riposte_cosine_prepare(blocks, 2 * bits))
  }
  list(scale = scale, bits = bits, blocks = pieces)
}

riposte_cosine_bounds <- function(plan, G) {
  lower <- upper <- gmp::as.bigz(rep(0, ncol(G)))
  for (b in plan$blocks) {
    sums <- crossprod(G[b$ix, , drop = FALSE], b$pieces)
    treated <- riposte_exact_assemble(sums, 1)$num
    center <- abs(b$n * treated - b$offset)
    low <- center - b$radius
    low[as.logical(low < 0)] <- 0
    high <- center + b$radius
    factor <- plan$scale * (b$n - 1)
    lower <- lower + (factor * low^2) %/% b$hi
    upper <- upper + riposte_cosine_ceiling(factor * high^2, b$lo)
  }
  list(lower = lower, upper = upper)
}
