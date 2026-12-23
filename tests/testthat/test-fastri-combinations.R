# Reconstruct the p-values from the actual fastRI columns. Two samplers
# can both follow the design and give different columns for a given seed.
# The helpers in helper-exact*.R compute the scores and combinations from
# their definitions, independently of the implementation in R/.
test_that("unadjusted combinations use the same fastRI assignments and count ties", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  old <- options("riposte.batch_entries")
  on.exit(options(old))
  for (blocked in c(TRUE, FALSE)) {
    d <- sampler_study()
    if (!blocked) { d$b <- factor(rep(1L, nrow(d))) }
    f <- if (blocked) { y ~ z | b } else { y ~ z }
    G <- sampler_columns(d, 59L, 719L)
    end <- .Random.seed
    scores <- exact_scores_all(exact_decimals(d$y, 2), d$b)
    # Width seven leaves a short final batch. Compare it with a single
    # batch including the observation and all 59 random columns.
    check <- function(stat, p, alternative = "two.sided",
                      screen = riposte_screen_control(), chosen = stat) {
      for (width in c(7L, 60L)) {
        options(riposte.batch_entries = nrow(d) * width)
        fit <- riposte_test(f, d, sampler = "fastRI", nresample = 59L,
                            seed = 719L, decimals = 2, statistic = stat,
                            alternative = alternative, screen = screen)
        expect_identical(.Random.seed, end)
        expect_identical(fit$sampler, "fastRI")
        expect_identical(fit$combination, chosen)
        expect_identical(fit$p.value, p, label = paste(stat, alternative, width))
      }
      fit
    }

    for (side in c("two.sided", "greater", "less")) {
      max_p <- exact_max(scores, d$b, G, side)$p.value
      check("max", max_p, side)
      members <- exact_member_p(scores, d$b, G, alternative = side, quadratic = FALSE)
      cauchy_p <- exact_cauchy_p(members)$p.value
      check("cauchy", cauchy_p, side)
      if (side == "two.sided") {
        # The raw scores and ranks are correlated in both designs.
        # With a cutoff of one the screen must choose the Cauchy test.
        check("screen", cauchy_p, screen = riposte_screen_control("threshold", 1),
              chosen = "cauchy")
      }
    }

    q <- exact_quadratic(scores, d$b, G)
    quadratic <- check("quadratic", share_at_least_first(q$q))
    expect_equal(quadratic$df, length(q$kept))
    # Shrinking fully to the diagonal gives the sum of squares of the
    # standardized sums, including the correlated representations.
    diagonal <- Reduce(`+`, exact_squares(scores, d$b, G))
    check("screen", share_at_least_first(diagonal),
          screen = riposte_screen_control(lambda = 1), chosen = "quadratic")
    seven <- exact_member_p(scores, d$b, G)
    hybrid <- check("hybrid", exact_cauchy_p(seven)$p.value)
    expect_equal(hybrid$component_p, seven[1, ], tolerance = 1e-14)
  }
})

test_that("each combination uses whole schools as the randomized units", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  d <- sampler_study()
  sizes <- rep(2:5, 4)
  school <- rep(seq_len(nrow(d)), sizes)
  pupils <- d[school, ]
  pupils$school <- school
  pupils$y <- pupils$y + (2 * sequence(sizes) - sizes[school] - 1) / 100
  G <- sampler_columns(d, 41L, 602L)
  end <- .Random.seed
  old <- options(riposte.batch_entries = 5L * nrow(d))
  on.exit(options(old))
  observed <- sampler_record_batches()
  for (stat in c("max", "quadratic", "cauchy", "hybrid", "screen")) {
    observed$batches <- list()
    fit <- riposte_test(y ~ z | b, pupils, clusters = "school", seed = 602L,
                        sampler = "fastRI", statistic = stat, decimals = 2,
                        nresample = 41L)
    expect_identical(.Random.seed, end)
    expect_equal(fit$n_clusters, nrow(d))
    expect_identical(vapply(observed$batches, ncol, integer(1)), c(rep(5L, 8), 2L))
    expect_identical(unname(do.call(cbind, observed$batches)), unname(G))
  }
})

test_that("ties include repeats and different assignments at the same distance", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  d <- data.frame(y = c(1, 0), z = c(1, 0), b = factor(c(1, 1)))
  G <- sampler_columns(d, 30L, 719L)
  # With one representation every repeat of the treated high score
  # is as extreme as the observation. No other column qualifies.
  hits <- sum(G[1, ])
  expect_true(hits > 1 && hits < ncol(G))
  for (stat in c("max", "cauchy")) {
    fit <- riposte_test(y ~ z, d, sampler = "fastRI", statistic = stat,
                        representations = list(raw = identity), nresample = 30L,
                        seed = 719L, alternative = "greater")
    expect_identical(fit$p.value, hits / 31)
  }

  # With two people the two distinct assignments give opposite
  # centered sums. Both must count in every two-sided test.
  for (stat in c("max", "cauchy", "hybrid", "quadratic", "screen")) {
    fit <- riposte_test(y ~ z, d, sampler = "fastRI", statistic = stat,
                        representations = list(raw = identity), nresample = 30L,
                        seed = 719L)
    expect_equal(fit$p.value, 1)
  }
})
