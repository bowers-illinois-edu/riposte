# A researcher keeps three blocks after subsetting. R still lists block 4.
# We hold the row order and the order of the three observed levels fixed
# so the same seed should give the same assignments within each sampler.
unused_block_study <- function() {
  data.frame(
    y = c(1.2, 2.8, 0.1,  0.7, 6.3, 2.6, 5.5,  1.7, 8.0, 2.9, 1.6, 4.1),
    z = c(0, 1, 0,        0, 1, 1, 0,          1, 0, 0, 0, 1),
    b = factor(rep(1:3, c(3, 4, 5)), levels = 1:4)
  )
}

test_that("an unused level leaves the raw max statistic and p-value unchanged", {
  d <- unused_block_study()
  fit <- function(data) {
    riposte_test(y ~ z | b, data, statistic = "max", representations = list(raw = identity),
                 nresample = 31, seed = 723)
  }
  reference <- fit(droplevels(d))
  actual <- fit(d)
  expect_equal(actual$nblocks, 3L)
  expect_identical(actual$statistic, reference$statistic)
  expect_identical(actual$p.value, reference$p.value)
})

check_unused_minp <- function(sampler) {
  d <- unused_block_study()
  # The unused level can also be between two observed levels. Sorting
  # the remaining labels would change which block gets each random draw.
  d$b <- factor(d$b, levels = c(3, 4, 1, 2))
  fit <- function(block) {
    riposte_test(y ~ z, d, blocks = block, sampler = sampler, nresample = 31, seed = 723)
  }
  reference <- fit(droplevels(d$b))
  # If both calls sort the labels, they can agree on the wrong draws.
  # Number the blocks in level order (3, 1, 2), so the first three
  # rows are in the second block, the next four in the third.
  ordered <- fit(rep(c(2L, 3L, 1L), c(3, 4, 5)))
  expect_identical(reference$component_p, ordered$component_p)
  expect_identical(reference$p.value, ordered$p.value)
  actual <- fit(d$b)
  expect_equal(actual$nblocks, 3L)
  expect_identical(actual$component_p, reference$component_p)
  expect_identical(actual$statistic, reference$statistic)
  expect_identical(actual$p.value, reference$p.value)
}

test_that("the default min-p test ignores an unused block level", {
  check_unused_minp("riposte")
})

test_that("min-p with the fastRI sampler ignores an unused block level", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  check_unused_minp("fastRI")
})

test_that("an unused block level leaves per-representation results unchanged", {
  d <- unused_block_study()
  reference <- riposte_components(y ~ z | b, droplevels(d), nresample = 31, seed = 723)
  actual <- riposte_components(y ~ z | b, d, nresample = 31, seed = 723)
  expect_equal(actual$nblocks, 3L)
  expect_identical(actual$scores, reference$scores)
  expect_identical(actual$Sigma, reference$Sigma)
  expect_identical(actual$component_p, reference$component_p)
})

# Both "" and an explicit NA level name observed pairs. Only "unused"
# has no rows. The last unit is always treated, so its outcome contributes
# to every treated sum even though it adds no variance.
unused_block_pairs <- function() {
  data.frame(
    y = c(1.25, 3.25, 2.5, 6.5, 0.5),
    z = c(0, 1, 0, 1, 1),
    b = factor(c("", "", NA, NA, "fixed"),
               levels = c("fixed", "unused", "", NA), exclude = NULL)
  )
}

test_that("only observed blocks contribute to the null mean and variance", {
  d <- unused_block_pairs()
  # One treated unit per pair gives four equally likely treated sums.
  sums <- 0.5 + c(1.25 + 2.5, 1.25 + 6.5, 3.25 + 2.5, 3.25 + 6.5)
  moments <- riposte_sw_moments(d$y, d$z, d$b)
  expect_equal(as.numeric(moments$mu), mean(sums))
  expect_equal(as.numeric(moments$Sigma), mean((sums - mean(sums))^2))
})

test_that("a user score receives only blocks with observations", {
  d <- unused_block_pairs()
  # Each observed block has a first outcome. Subtracting it before
  # centering gives the same scores as centering the raw outcomes.
  change <- function(x) { x - x[[1L]] }
  scores <- riposte_score_matrix(d$y, d$b, list(change = change))
  expect_equal(as.numeric(scores$scores), c(-1, 1, -2, 2, 0))
})

test_that("an unused pair label adds no sign to the matched-pair test", {
  d <- data.frame(y = c(1.1, 1.3, 3.2, 2.5, 0.7, 1.8, 2.3, 5.2),
                  z = rep(0:1, 4), pair = factor(rep(1:4, each = 2), levels = 1:5))
  fit <- function(data) {
    riposte_test(y ~ z | pair, data, gamma = 1, nresample = 2^4,
                 representations = riposte_pair_reps(c("wilcoxon", "brown")))
  }
  reference <- fit(droplevels(d))
  actual <- fit(d)
  expect_true(actual$enumerated)
  expect_equal(actual$nblocks, 4L)
  expect_identical(actual$statistic, reference$statistic)
  expect_identical(actual$p.value, reference$p.value)
})

test_that("an unused level cannot hide a missing block code", {
  d <- unused_block_pairs()
  # Rows 3 and 4 belong to a block named NA. Row 1 now has no block.
  # Dropping levels before checking for missing codes can put it in
  # that observed block, which would change the design.
  is.na(d$b)[1L] <- TRUE
  expect_error(riposte_test(y ~ z | b, d), "block.*missing")
})
