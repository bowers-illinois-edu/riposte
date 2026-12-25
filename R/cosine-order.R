## For empirical component p-values only the order of the cosine totals
## matters. Certify the scores once, then use ordinary R arithmetic on
## each batch. Keep the original comparison for any uncertain ordering.

riposte_cosine_scaled <- function(plan, blocks) {
  if (!length(blocks) || length(blocks) > 20L ||
      .Machine$double.base != 2 || .Machine$double.digits != 53 ||
      !.Machine$double.rounding %in% c(2, 5)) { return(NULL) }

  scores <- vector("list", length(blocks))
  for (i in seq_along(blocks)) {
    n <- blocks[[i]]$n
    m <- blocks[[i]]$m
    if (n > 50 || m > 25 || n * (n - 1) > 102 * (n - m)) { return(NULL) }

    # See cosine-bounds.R. For one unit, replace the treated sum in A
    # by its score and subtract the block total once. Enclose the square
    # of the standardized score times 2^49, keeping the denominators
    # b$hi and b$lo respectively. Discard the sign if A could be zero.
    b <- plan$blocks[[i]]
    lower <- abs(b$center) - b$error
    lower[as.logical(lower < 0)] <- 0
    upper <- abs(b$center) + b$error
    factor <- gmp::as.bigz(2)^98 * (n - 1)
    low2 <- lower^2 * factor
    high2 <- upper^2 * factor

    # R's square root only suggests an integer. Verify its error is at
    # most one by squaring both endpoints and comparing exact integers.
    q <- round(sqrt(as.numeric(low2) / as.numeric(b$hi)))
    if (any(!is.finite(q)) || any(q >= 2^53)) { return(NULL) }
    whole <- gmp::as.bigz(q)
    if (any(gmp::as.bigz(pmax(q - 1, 0))^2 * b$hi > low2) ||
        any((whole + 1)^2 * b$lo < high2)) { return(NULL) }
    scores[[i]] <- q * sign(b$center)
  }
  scores
}

riposte_cosine_approx <- function(scores, blocks, G) {
  total <- numeric(ncol(G))
  for (i in seq_along(scores)) {
    # For standardized scores s, sum(s^2) = n*(n-1)/(m*(n-m)).
    # By Cauchy-Schwarz any m selected scores have absolute sum at
    # most sqrt(102). Thus every partial integer sum fits below
    # 2^49*sqrt(102) + 25 < 2^53. Use column sums to avoid depending
    # on the precision of a matrix multiplication library.
    ix <- blocks[[i]]$ix
    x <- colSums(G[ix, , drop = FALSE] * scores[[i]]) / 2^49

    # Applying the same inequality to the centered treatment indicators
    # bounds the true absolute sum by sqrt(n-1) <= 7. With u = 25/2^49
    # the error after squaring, rounding and flooring in units of 2^-40
    # is at most 2^40*(14*u + u^2) + 1/128 + 1 < 2 per block.
    # Even 20 blocks contribute less than 20*50*2^40 < 2^53 in total.
    total <- total + floor((x * x) * 2^40)
  }
  total
}

riposte_cosine_order <- function(plan, blocks, batches, bits) {
  # Equal error radii let us sort the centers. An adjacent gap strictly
  # above twice the radius separates all earlier from all later values.
  # Overlap (including touching endpoints) never establishes equality.
  total <- unlist(batches, use.names = FALSE)
  ord <- order(total, method = "radix")
  close <- diff(total[ord]) <= 4 * length(blocks)
  uncertain <- c(FALSE, close) | c(close, FALSE)
  positions <- which(uncertain)
  key <- order(ord)
  if (length(positions)) {
    # Restore just the uncertain assignments in their original batches.
    # Resolve all of them together because a tie may cross a batch edge.
    keep <- uncertain[key]
    end <- 0
    selected <- lapply(bits, function(batch) {
      indices <- end + seq_len(ncol(batch))
      end <<- end + ncol(batch)
      # Reuse the packed matrix when every column needs comparison.
      use <- keep[indices]
      if (all(use)) { return(batch) }
      batch[, use, drop = FALSE]
    })
    selected <- Filter(function(batch) { ncol(batch) > 0 }, selected)
    bounds <- lapply(selected, function(batch) {
      G <- as.integer(rawToBits(batch))
      dim(G) <- c(8 * nrow(batch), ncol(batch))
      riposte_cosine_bounds(plan, G)
    })
    precise <- riposte_cosine_resolve(plan, bounds, blocks, do.call(cbind, selected))
    if (all(keep)) { return(precise) }

    # Assign each resolved total its last tied position among the
    # uncertain columns. Strictly separated columns keep their positions.
    more <- riposte_exact_counts(precise$num)$more
    key[keep] <- positions[length(positions) - more]
  }
  # The empirical p-value calculation uses only these ordered integers.
  # There is no denominator because these are ranks, not chi-square values.
  list(num = gmp::as.bigz(key), df = length(blocks))
}
