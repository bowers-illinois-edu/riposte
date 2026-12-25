# The private tests check the arithmetic. These tests start with
# individual records so the formula, cluster means and choice of
# reference distribution all have to agree with that arithmetic.
skip_if_not_installed("fastRI", minimum_version = "0.2.2")

enumeration_pupils <- function() {
  # The six means in listed_schools() are 3.1, 3.2, 3.3, 2.1, 2.2, 2.3.
  school <- rep(LETTERS[1:6], c(1, 2, 3, 3, 1, 2))
  data.frame(school, district = rep(1:2, each = 6),
             z = as.numeric(school %in% c("C", "F")),
             y = c(3.10, 3.18, 3.22, 3.26, 3.31, 3.33,
                   2.06, 2.11, 2.13, 2.20, 2.29, 2.31))
}

test_that("the default min-p counts all nine school pairs once", {
  pupils <- enumeration_pupils()
  # We treated the highest school in each district. Of the nine
  # minima, two tie the observed one and one is smaller. The number
  # of treated pupils varies even though we always treat two schools.
  set.seed(719)
  before <- .Random.seed
  fit <- riposte_test(y ~ z | district, pupils, clusters = "school",
                      engine = "enumerate")
  expect_identical(.Random.seed, before)
  expect_s3_class(fit, "riposte_test")
  expect_identical(fit$engine, "enumerate")
  expect_true(fit$enumerated)
  expect_equal(fit$n_assignments, 9)
  expect_identical(fit$nresample, 0L)
  expect_true(fit$clustered)
  expect_equal(c(fit$n_units, fit$n_clusters, fit$nblocks), c(12, 6, 2))
  expect_identical(fit$combination, "minp")
  expect_identical(fit$alternative, "two.sided")
  expect_identical(fit$minp$pvalue, "midp")
  expect_true(fit$minp$quadratic)
  d <- listed_schools(TRUE)
  P <- exact_member_p(d$scores, d$block, d$G)
  expect_equal(fit$component_p, P[1, ], tolerance = 1e-14)
  expect_identical(fit$p.value, 3 / 9)
  text <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(text, "Exact enumeration of all 9 cluster assignments", fixed = TRUE)
  expect_false(grepl("re-randomizations|assignment sampler", text))
})

test_that("all six tests use the 15 choices of two schools without districts", {
  pupils <- enumeration_pupils()
  d <- listed_schools(FALSE)
  # Compare with all 15 pairs in the matrix calculation, including
  # default shrinkage for screen. Repeating CF changes min-p to 10/16.
  tails <- c(minp = 7, max = 14, quadratic = 5, cauchy = 14, hybrid = 14, screen = 8)
  for (method in names(tails)) {
    reference <- listed_fit(d$des, d$G, NULL, statistic = method)
    fit <- riposte_test(y ~ z, pupils, clusters = "school", statistic = method,
                        engine = "enumerate", batch_size = 4L)
    expect_equal(fit$n_assignments, 15)
    expect_identical(fit$requested, method)
    expect_identical(fit$combination, reference$combination)
    expect_equal(fit$statistic, reference$statistic, tolerance = 1e-12)
    expect_identical(fit$p.value, tails[[method]] / 15)
  }
})

test_that("changing the component tails preserves enumeration of the minima", {
  # The normal and chi-square option changes the component values.
  # We still compare the minima across all 15 assignments.
  d <- listed_schools(FALSE)
  dat <- data.frame(y = d$des$y, z = d$des$z)
  tails <- c(midp = 7, randomization = 9, asymptotic = 11)
  for (rule in names(tails)) {
    fit <- riposte_test(y ~ z, dat, engine = "enumerate", batch_size = 1L,
                        minp = riposte_minp_control(pvalue = rule))
    P <- exact_member_p(d$scores, d$block, d$G, rule)
    if (rule == "asymptotic") { P <- exp(P) }
    expect_equal(fit$component_p, P[1, ], tolerance = 1e-13)
    expect_identical(fit$minp$pvalue, rule)
    expect_identical(fit$p.value, tails[[rule]] / 15)
    expect_equal(fit$n_assignments, 15)
    # Even with asymptotic component tails, the final reference is
    # the entire list of assignments.
    text <- paste(utils::capture.output(print(fit)), collapse = "\n")
    expect_match(text, "Exact enumeration of all 15 (individual |treatment )?assignments")
    expect_false(grepl("re-randomizations|approximate p-value", text))
  }
})

test_that("the block cosine stays with the rank sum for each assignment", {
  # One person per district receives treatment. For CD the centered
  # ranks cancel. Only the four endpoint pairs attain the maximum
  # cosine. Omitting cosine would give 9/9 instead of 4/9.
  d <- data.frame(y = c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3),
                  z = c(0, 0, 1, 1, 0, 0), b = rep(1:2, each = 3))
  control <- riposte_minp_control(quadratic = FALSE, block = list(cosine = riposte_cosine))
  fit <- riposte_test(y ~ z | b, d, engine = "enumerate", batch_size = 4L,
                      representations = list(rank = riposte_rank), minp = control)
  expect_equal(fit$component_p, c(rank = 7.5, block_cosine = 2) / 9,
               tolerance = 1e-14)
  expect_identical(fit$p.value, 4 / 9)
  expect_false(fit$minp$quadratic)
  expect_equal(fit$n_assignments, 9)
})

test_that("one-sided tests include the unique extreme assignment once", {
  # The largest two outcomes maximize both sums. The smallest two
  # minimize both. Each pair has probability 1/21 under the design.
  d <- data.frame(y = c(.1, .3, .4, .8, .9, 1.2, 3.5))
  for (side in c("greater", "less")) {
    d$z <- if (side == "greater") { d$y >= 1.2 } else { d$y <= .3 }
    for (method in c("minp", "cauchy", "max")) {
      fit <- riposte_test(y ~ z, d, engine = "enumerate", statistic = method,
                          representations = riposte_reps_default()[1:2],
                          alternative = side, batch_size = 4L)
      expect_identical(fit$alternative, side)
      expect_identical(fit$p.value, 1 / 21)
      if (method == "minp") {
        expect_false(fit$minp$quadratic)
        expect_equal(fit$component_p, c(raw = 1, rank = 1) / 42, tolerance = 1e-14)
      }
    }
  }
})

test_that("the size limits use schools and a small p-value prints above zero", {
  # In 15 pairs of schools we treated the higher mean each time.
  # Just one of 2^15 assignments maximizes the sum. Its probability
  # would print as 0.0000 with the old four-decimal format.
  # Counting 1800 pupils instead of 30 schools would exceed 50 million labels.
  school <- rep(1:30, each = 60)
  pupils <- data.frame(school, district = (school + 1) %/% 2,
                       z = school %% 2 == 0, y = school / 10 + rep(1:60, 30) / 1000)
  fit <- riposte_test(y ~ z | district, pupils, clusters = "school",
                      statistic = "max", representations = list(raw = identity),
                      engine = "enumerate", alternative = "greater")
  expect_equal(fit$n_assignments, 2^15)
  expect_identical(fit$p.value, 1 / 2^15)
  line <- grep("p-value =", utils::capture.output(print(fit)), value = TRUE, fixed = TRUE)
  expect_length(line, 1L)
  shown <- as.numeric(sub(".*p-value = *", "", line))
  expect_gt(shown, 0)
  expect_equal(shown / fit$p.value, 1, tolerance = 0.001)
})
