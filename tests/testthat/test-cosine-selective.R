# Supply the observation once. Give riposte only the remaining columns
# when it requests redraws, so that a tie can span two batches.
cosine_minp_batches <- function(y, block, G, rule, width) {
  old <- options(riposte.batch_entries = width * nrow(G))
  on.exit(options(old))
  used <- 1L
  draw <- function(k) {
    take <- used + seq_len(k)
    used <<- used + k
    G[, take, drop = FALSE]
  }
  des <- riposte_read_outcomes(list(y = y, z = G[, 1], block = block))
  fit <- riposte_test_exact(
    des, list(raw = identity), draw, "minp", riposte_screen_control(),
    minp_pvalue = rule, minp_block = list(cosine = riposte_cosine),
    nresample = ncol(G) - 1L
  )
  expect_equal(used, ncol(G))
  fit
}

# With distinct outcomes the cosine scores at ranks r and 47-r cancel.
# In the first block we treat eight people. For the ranks in 'near' the
# sum of cos(pi*r/47) is between -7.001e-9 and -7.000e-9. One way to
# check is to sum the cosine series through degree 36 at the fraction
# 3.14159265358979323846 for pi. The error per cosine is below pi^38/38! + 1e-20.
# Squaring and dividing by 8*38/(2*46) gives a contribution between
# 1.48e-17 and 1.49e-17. In the pair we always get 1, so both 1 and
# 1 plus that contribution round to 1 in R.
cosine_small_gap <- function() {
  near <- c(4, 14, 17, 18, 27, 31, 34, 44)
  G <- vapply(list(near, 1:8, c(1:4, 43:46), near, c(5:8, 39:42)), function(r) {
    c(as.numeric(1:46 %in% r), 1, 0)
  }, numeric(48))
  list(y = c(1:46, -0.5, 0.5), block = factor(rep(1:2, c(46, 2))), G = G)
}

test_that("unequal cosine totals that round to one keep their order across batches", {
  d <- cosine_small_gap()
  # Only column 2 exceeds the observation. Column 4 repeats it. Columns
  # 3 and 5 each contain four reflected pairs so they tie below it.
  # The raw sums in the large block are 189-188, 36-188, 0, 1, 0.
  # After subtracting 1/2 for the pair the four small absolute sums tie.
  # Thus only columns 1, 2 and 4 attain a minimum as small as observed.
  for (rule in c("randomization", "midp")) {
    p <- if (rule == "midp") { c(raw = 3/5, block_cosine = 2/5) } else {
      c(raw = 1, block_cosine = 3/5)
    }
    for (width in c(1L, 2L, 5L)) {
      fit <- cosine_minp_batches(d$y, d$block, d$G, rule, width)
      expect_equal(fit$component_p, p, tolerance = 1e-14)
      expect_equal(fit$statistic, min(p), tolerance = 1e-14)
      expect_identical(fit$p.value, 3/5)
    }
  }
})

# Count columns in the existing high precision calculation. Elapsed time
# varies by machine. The p-values alone cannot tell us if we saved work.
cosine_record_columns <- function() {
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  seen <- new.env(parent = emptyenv())
  seen$batches <- list()
  original <- riposte_cosine_bounds
  record <- function(plan, G) {
    seen$batches[[length(seen$batches) + 1L]] <- G
    original(plan, G)
  }
  testthat::local_mocked_bindings(riposte_cosine_bounds = record,
                                  .package = "riposte", .env = parent.frame())
  seen
}

# The proposed error calculation assumes 53 binary digits and rounding
# to nearest. Other machines may need the original calculation throughout.
cosine_require_binary64 <- function() {
  skip_if_not(.Machine$double.base == 2 && .Machine$double.digits == 53 &&
                .Machine$double.rounding %in% c(2, 5))
}

test_that("a close comparison does not require extra precision for a distant draw", {
  cosine_require_binary64()
  seen <- cosine_record_columns()
  d <- cosine_small_gap()
  for (rule in c("randomization", "midp")) {
    seen$batches <- list()
    cosine_minp_batches(d$y, d$block, d$G, rule, 2L)
    # Only column 2 treats all eight lowest ranks. It arrives in the
    # same batch as the observation, well above the four close totals.
    distant <- vapply(seen$batches, function(G) {
      sum(colSums(G[1:8, , drop = FALSE]) == 8)
    }, numeric(1))
    total <- sum(vapply(seen$batches, ncol, integer(1)))
    expect_true(total > sum(distant), info = rule)
    expect_equal(sum(distant), 0, info = rule)
  }
})

test_that("separated cosine totals need no high precision sums at the design limits", {
  cosine_require_binary64()
  seen <- cosine_record_columns()
  # In 19 blocks treat 25 of 50. In the last treat 23 of 34 so that
  # n*(n-1)/(n-m) = 34*33/11 = 102, the upper limit. In the first block
  # treat ranks 1 through 24 plus k. As k rises the positive cosine
  # sum and the absolute raw sum both decrease. Rank 27 comes third.
  block <- factor(rep(1:20, c(rep(50, 19), 34)))
  y <- c(rep(1:50, 19), 1:34)
  G <- vapply(c(27, 25, 29, 26, 28), function(k) {
    z <- as.numeric(y <= ifelse(block == 20, 23, 25))
    z[25] <- 0
    z[k] <- 1
    z
  }, numeric(length(y)))
  for (rule in c("randomization", "midp")) {
    seen$batches <- list()
    fit <- cosine_minp_batches(y, block, G, rule, 2L)
    p <- if (rule == "midp") { 2.5/5 } else { 3/5 }
    expect_equal(fit$component_p, c(raw = p, block_cosine = p), tolerance = 1e-14)
    expect_identical(fit$p.value, 3/5)
    expect_equal(sum(vapply(seen$batches, ncol, integer(1))), 0, info = rule)
  }
})

test_that("the original calculation covers designs outside the arithmetic limits", {
  seen <- cosine_record_columns()
  # Exceed the limits on block size, treated units, n*(n-1)/(n-m)
  # or usable blocks. For both draws we treat the lowest m ranks
  # except that in the second draw we replace rank m by m+1 once.
  designs <- list(c(51, 25, 2), c(30, 26, 2), c(26, 25, 2), c(3, 1, 21))
  for (design in designs) {
    n <- design[1]
    m <- design[2]
    block <- factor(rep(seq_len(design[3]), each = n))
    y <- rep(seq_len(n), design[3])
    z <- as.numeric(y <= m)
    G <- cbind(z, z)
    G[c(m, m + 1), 2] <- c(0, 1)
    for (rule in c("randomization", "midp")) {
      seen$batches <- list()
      fit <- cosine_minp_batches(y, block, G, rule, 1L)
      p <- if (rule == "midp") { 1/4 } else { 1/2 }
      expect_equal(fit$component_p[["block_cosine"]], p, tolerance = 1e-14)
      expect_identical(fit$p.value, 1/2)
      expect_equal(sum(vapply(seen$batches, ncol, integer(1))), 2)
    }
  }
})
