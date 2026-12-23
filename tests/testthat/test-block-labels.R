# Rows 1 and 3 form one pair, rows 2 and 4 the other. With one fair
# coin per pair, the four equally likely treated sums are 3, 6, 7, 10.
label_pairs <- function(b) {
  data.frame(y = c(1, 2, 4, 6), z = c(0, 0, 1, 1), b = b)
}

expect_pair_statistic <- function(fit) {
  sums <- c(3, 6, 7, 10)
  variance <- mean((sums - mean(sums))^2)
  expect_equal(fit$nblocks, 2)
  expect_equal(fit$statistic, (10 - mean(sums)) / sqrt(variance))
}

check_pair_test <- function(b, sampler = "riposte") {
  d <- label_pairs(b)
  fit <- riposte_test(y ~ z | b, data = d, statistic = "max", sampler = sampler,
                      representations = list(raw = identity), nresample = 63, seed = 53)
  expect_pair_statistic(fit)
  # Use known integer IDs for the reference draws. Both higher outcomes
  # occur second in their pair. Swapping pair order preserves the event
  # that both higher or both lower outcomes receive treatment.
  d$b <- rep(1:2, 2)
  if (sampler == "fastRI") {
    a <- sampler_columns(d, 63L, 53L)
  } else {
    set.seed(53, kind = "L'Ecuyer-CMRG")
    a <- riposte_block_draws(d$z, d$b, nresample = 63)
  }
  expect_true(all(colSums(a[c(1, 3), ]) == 1))
  expect_true(all(colSums(a[c(2, 4), ]) == 1))
  # Include the observed assignment in the two-sided permutation p-value.
  sums <- as.numeric(d$y %*% a)
  expect_equal(fit$p.value, mean(sums %in% c(3, 10)))
}

test_that("the formula preserves pairs whose numeric IDs print alike", {
  check_pair_test(rep(c(1e15, 1e15 + 1), 2))
})

test_that("the optional fastRI sampler receives both pairs", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  check_pair_test(rep(c(1e15, 1e15 + 1), 2), sampler = "fastRI")
})

test_that("the blocks argument preserves the same numeric pairs", {
  d <- label_pairs(rep(c(1e15, 1e15 + 1), 2))
  fit <- riposte_test(y ~ z, data = d, blocks = d$b, statistic = "max",
                      representations = list(raw = identity), nresample = 31, seed = 52)
  expect_pair_statistic(fit)
})

test_that("each random draw treats one member of each original pair", {
  d <- label_pairs(rep(c(1e15, 1e15 + 1), 2))
  set.seed(53)
  a <- riposte_block_draws(d$z, d$b, nresample = 64)
  expect_true(all(colSums(a[c(1, 3), ]) == 1))
  expect_true(all(colSums(a[c(2, 4), ]) == 1))
})

test_that("scores and null moments use the original pairs", {
  d <- label_pairs(rep(c(1e15, 1e15 + 1), 2))
  scores <- riposte_score_matrix(d$y, d$b, list(raw = identity))
  # Pair means are (1 + 4)/2 and (2 + 6)/2.
  expect_equal(as.numeric(scores$scores), c(-1.5, -2, 1.5, 2))
  moments <- riposte_sw_moments(d$y, d$z, d$b)
  sums <- c(3, 6, 7, 10)
  expect_equal(as.numeric(moments$mu), mean(sums))
  expect_equal(as.numeric(moments$Sigma), mean((sums - mean(sums))^2))
})

test_that("full text IDs and reversed factor levels keep both pairs", {
  check_pair_test(rep(c("1000000000000000", "1000000000000001"), 2))
  check_pair_test(factor(rep(c("A", "B"), 2), levels = c("B", "A")))
})

test_that("an empty pair name keeps its outcomes in the test", {
  check_pair_test(rep(c("", "B"), 2))
})

test_that("a pair with an explicit NA level contributes to the test", {
  check_pair_test(addNA(rep(c(1, NA), 2)))
})

test_that("an actual missing block code is rejected", {
  d <- label_pairs(factor(rep(c(1, NA), 2)))
  expect_error(riposte_test(y ~ z | b, data = d), "block.*missing")
})

# Each school has a different number of pupils. The within-school
# deviations sum to zero, so school means are still 1, 2, 4 and 6.
label_schools <- function() {
  school <- rep(1:4, 2:5)
  d <- label_pairs(rep(1:2, 2))[school, ]
  d$g <- school
  d$y <- d$y + unlist(lapply(2:5, function(n) {
    (seq_len(n) - (n + 1) / 2) / 10
  }))
  d
}

test_that("two distinct control schools with similar IDs remain separate", {
  d <- label_schools()
  d$g <- c(1e15, 1e15 + 1, 3, 4)[d$g]
  fit <- riposte_test(y ~ z, data = d, clusters = "g", statistic = "max",
                      representations = list(raw = identity), nresample = 31, seed = 54)
  # Four schools, two treated. Compute the reference directly at school level.
  sums <- combn(c(1, 2, 4, 6), 2, sum)
  expect_equal(fit$n_clusters, 4)
  expect_equal(fit$statistic, (10 - mean(sums)) / sqrt(mean((sums - mean(sums))^2)))
})

test_that("numeric districts keep school assignments paired", {
  d <- label_schools()
  d$b <- c(1e15, 1e15 + 1)[d$b]
  fit <- riposte_test(y ~ z | b, data = d, clusters = "g", statistic = "max",
                      representations = list(raw = identity), nresample = 31, seed = 55)
  expect_equal(fit$n_clusters, 4)
  expect_pair_statistic(fit)
})

test_that("an explicit NA district survives aggregation to schools", {
  d <- label_schools()
  d$b <- addNA(c(1, NA)[d$b])
  fit <- riposte_test(y ~ z | b, data = d, clusters = "g", statistic = "max",
                      representations = list(raw = identity), nresample = 31, seed = 55)
  expect_equal(fit$n_clusters, 4)
  expect_pair_statistic(fit)
})

test_that("a school spanning two distinct numeric districts is rejected", {
  d <- label_schools()
  d$b <- c(1e15, 1e15 + 1)[d$b]
  d$b[1] <- d$b[3]
  expect_error(riposte_test(y ~ z | b, data = d, clusters = "g",
                            nresample = 31, seed = 56), "nest|spans")
})
