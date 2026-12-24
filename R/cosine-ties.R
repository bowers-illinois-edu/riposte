## Compare full totals, including cancellation across blocks of different
## sizes. We use the exact calculation only for overlapping bounds.

## Suppose the difference D is the sum of c_j * exp(2*pi*i*t_j), with
## rational coefficients and turns. Average |D|^2 over the substitutions
## t_j -> h*t_j for h coprime to the common order. Equality at h = 1
## implies equality for every h by conjugacy. Conversely every term of
## the average is nonnegative and h = 1 is included.
##
## In the expanded square the mean exponential for t_j - t_k is the
## mean of the primitive d-th roots, where d is the reduced denominator.
## This is mu(d)/phi(d) by the Ramanujan sum. We can compute that weight
## one prime at a time without building a polynomial of the common order.
riposte_cosine_zero <- function(differences, orders) {
  keep <- vapply(differences, function(x) { any(x != 0) }, logical(1))
  if (!any(keep)) { return(TRUE) }
  if (sum(keep) == 1L) { return(FALSE) }
  powers <- lapply(differences[keep], function(x) { which(x != 0) - 1L })
  coef <- do.call(c, unname(Map(function(x, k) { x[k + 1L] }, differences[keep], powers)))
  k <- gmp::as.bigz(unlist(powers, use.names = FALSE))
  q <- gmp::as.bigz(rep(orders[keep], lengths(powers)))
  primes <- unique(unlist(lapply(orders[keep], function(s) {
    as.numeric(gmp::factorize(s))
  })))
  average <- gmp::as.bigq(0)
  for (j in seq_along(k)) {
    numerator <- k[j] * q - k * q[j]
    denominator <- q * q[j]
    d <- denominator %/% gmp::gcd.bigz(denominator, numerator)
    weight <- gmp::as.bigq(rep(1, length(d)))
    for (p in primes) {
      multiple <- as.logical(d %% p == 0)
      weight[multiple] <- -weight[multiple] / (p - 1)
      weight[as.logical((d %/% p) %% p == 0 & multiple)] <- 0
    }
    average <- average + coef[j] * sum(coef * weight)
  }
  as.logical(average == 0)
}

## Group by order first. A single order requires just one comparison
## of rational coefficient vectors, even for many blocks.
riposte_cosine_equal <- function(blocks, packed) {
  q <- vapply(blocks, function(b) { 4 * (b$n + 1) }, numeric(1))
  orders <- unique(q)
  # Repeated draws and complementary assignments in balanced blocks
  # can tie without any polynomial calculation, even in a large block.
  moduli <- vector("list", length(orders))
  terms <- vector("list", length(blocks))
  by_order <- lapply(orders, function(s) { which(q == s) })
  difference <- function(i, left, right) {
    b <- blocks[[i]]
    x <- left[b$ix]
    y <- right[b$ix]
    if (all(x == y) || all(x != y)) { return(gmp::as.bigq(0)) }
    # With two distinct scores, centering and standardizing leave only
    # the number selected from either level. This also avoids constructing
    # a high-degree polynomial for a large block with two outcome values.
    if (b$binary) {
      low <- b$k == min(b$k)
      count <- sum(low)
      centered <- function(selected) {
        gmp::as.bigz(b$n) * sum(low & selected) - gmp::as.bigz(b$m) * count
      }
      delta <- (centered(x)^2 - centered(y)^2) * (b$n - 1)
      den <- gmp::as.bigz(b$m) * (b$n - b$m) * count * (b$n - count)
      return(gmp::as.bigq(delta, den))
    }
    a <- sort.int(b$k[x])
    d <- sort.int(b$k[y])
    if (all(a == d)) { return(gmp::as.bigq(0)) }
    # Reflection changes the sign of a centered sum only with a zero mean.
    if (b$symmetric && all(a + rev(d) == 2 * (b$n + 1))) {
      return(gmp::as.bigq(0))
    }
    if (is.null(terms[[i]])) {
      j <- match(q[i], orders)
      if (is.null(moduli[[j]])) {
        moduli[[j]] <<- riposte_cosine_modulus(q[i])
      }
      terms[[i]] <<- riposte_cosine_term(b, moduli[[j]])
    }
    term <- terms[[i]]
    riposte_poly_add(term(a), -term(d))
  }
  function(indices) {
    left <- as.logical(rawToBits(packed[, indices[1L]]))
    for (j in indices[-1L]) {
      right <- as.logical(rawToBits(packed[, j]))
      if (identical(left, right)) { next }
      delta <- lapply(by_order, function(ix) {
        Reduce(riposte_poly_add, lapply(ix, difference, left, right))
      })
      if (!riposte_cosine_zero(delta, orders)) { return(FALSE) }
    }
    TRUE
  }
}

## Sort upper bounds as integers. A gap larger than the widest interval
## proves strict separation. A smaller gap only tells us where to check.
riposte_cosine_resolve <- function(plan, bounds, blocks, packed) {
  equal <- NULL
  repeat {
    lower <- do.call(c, lapply(bounds, function(x) { x$lower }))
    upper <- do.call(c, lapply(bounds, function(x) { x$upper }))
    ord <- order(riposte_exact_counts(upper)$more, decreasing = TRUE)
    sorted <- upper[ord]
    gaps <- sorted[-1L] - sorted[-length(sorted)]
    groups <- cumsum(c(TRUE, as.logical(gaps > max(upper - lower))))
    ambiguous <- duplicated(groups) | duplicated(groups, fromLast = TRUE)
    if (!any(ambiguous)) { break }
    if (is.null(equal)) { equal <- riposte_cosine_equal(blocks, packed) }
    runs <- split(ord[ambiguous], groups[ambiguous])
    tied <- vapply(runs, equal, logical(1))
    if (all(tied)) { break }
    ## At least two distinct totals still overlap. Narrow the intervals
    ## using exactly the same assignments, keeping the original batch sizes.
    plan <- riposte_cosine_prepare(blocks, 2 * plan$bits)
    end <- 0
    bounds <- lapply(bounds, function(batch) {
      indices <- end + seq_along(batch$lower)
      end <<- end + length(indices)
      G <- matrix(as.integer(rawToBits(packed[, indices, drop = FALSE])),
                  ncol = length(indices))
      riposte_cosine_bounds(plan, G)
    })
  }
  # The smallest upper endpoint represents the entire tie. The groups
  # are strictly separated, so this preserves their exact order. For a
  # chi-square tail gmp converts positive fractions by rounding down.
  # Approaching a representable value such as 3 from below would give
  # the preceding R number and split a tie with another block statistic.
  first <- which(!duplicated(groups))
  value <- sorted[first]
  if (any(lower == 0)) { value[1L] <- 0 }
  list(num = value[groups][order(ord)], den = plan$scale, df = length(blocks))
}

## Retain only one bit per assignment indicator, with padding at the end
## of each column. A tie can involve columns in different batches.
riposte_cosine_collector <- function(centered, z, block, order_only = FALSE) {
  blocks <- lapply(unname(split(seq_along(z), block)), function(ix) {
    n <- length(ix)
    m <- sum(z[ix])
    if (m == 0 || m == n || all(centered[ix] == 0)) { return(NULL) }
    # Midranks always have mean (n+1)/2, including when outcomes tie.
    k <- 2 * centered[ix] + (n + 1)
    ranks <- sort.int(k)
    list(ix = ix, n = n, m = m, k = k, binary = length(unique(k)) == 2L,
         symmetric = all(ranks + rev(ranks) == 2 * (n + 1)))
  })
  blocks <- Filter(Negate(is.null), blocks)
  plan <- riposte_cosine_prepare(blocks, 96)
  scores <- if (order_only) { riposte_cosine_scaled(plan, blocks) }
  batches <- list()
  bits <- list()
  padding <- (-length(z)) %% 8
  function(G = NULL) {
    if (is.null(G)) {
      if (!is.null(scores)) {
        return(riposte_cosine_order(plan, blocks, batches, bits))
      }
      return(riposte_cosine_resolve(plan, batches, blocks, do.call(cbind, bits)))
    }
    i <- length(batches) + 1L
    batches[[i]] <<- if (is.null(scores)) {
      riposte_cosine_bounds(plan, G)
    } else {
      riposte_cosine_approx(scores, blocks, G)
    }
    if (padding > 0) { G <- rbind(G, matrix(0, padding, ncol(G))) }
    bits[[i]] <<- matrix(packBits(as.raw(G)), ncol = ncol(G))
    invisible(NULL)
  }
}
