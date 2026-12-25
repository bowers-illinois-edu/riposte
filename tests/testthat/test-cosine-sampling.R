# School means in blocks of 4, 3, 4 and 3. Include a tie in the third
# block and no variation in the fourth. Both blocks still get redraws.
cosine_schools <- function() {
  # Treat ranks 1 and 3 in block one. Their contribution plus an
  # endpoint in block three ties ranks 1 and 2 plus a middle school:
  # 1 + 4 = 5 + 0 in doubled units. Ordinary ranks break this tie.
  data.frame(y = c(1, 2, 4, 7, 0.1, 2, 4, 1, 2, 2, 3, 4, 4, 4),
             z = c(1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0),
             b = factor(rep(1:4, c(4, 3, 4, 3))))
}

# Twice the cosine statistic is an integer here. In block one the
# two positive scores have sum sqrt(5)/2 and difference 1/2. With
# variance 1/2 for the treated sum, we get 5 for ranks 1 and 2 or
# their complement, 1 for 1 and 3 or their complement, 0 otherwise.
# In block two an endpoint contributes twice 3/2. In block three
# the midranks are 1, 2.5, 2.5, 4 so the scores are proportional to
# (1, 0, 0, -1). An endpoint contributes twice 1/(2/4).
cosine_twice <- function(G) {
  5 * (G[1, ] == G[2, ]) + (G[1, ] == G[3, ]) +
    3 * (1 - G[6, ]) + 4 * (G[8, ] + G[11, ])
}

check_cosine_sampling <- function(sampler, outside = FALSE) {
  d <- cosine_schools()
  if (outside) {
    # With 51 schools in block five we exceed the limit of 50.
    # Three equally frequent outcomes give scores proportional to
    # (1, 0, -1). With one treated, an endpoint again contributes 3/2.
    extra <- data.frame(y = rep(1:3, each = 17), z = c(1, rep(0, 50)),
                        b = factor(rep(5, 51)))
    d <- rbind(d, extra)
  }
  # Give each school pupils with deviations in tenths summing to zero.
  # We can then calculate all eight components from the school means.
  sizes <- rep_len(2:5, nrow(d))
  school <- rep(seq_len(nrow(d)), sizes)
  pupils <- d[school, ]
  pupils$school <- school
  pupils$y <- pupils$y + (2 * sequence(sizes) - sizes[school] - 1) / 10
  G <- if (sampler == "fastRI") {
    sampler_columns(d, 38L, 719L)
  } else {
    draws_for_seed(d$z, d$b, 38L, 719L)
  }
  end <- .Random.seed
  twice <- cosine_twice(G)
  if (outside) {
    # After the first 14 schools we have 17 low, 17 middle and 17 high.
    middle <- 14L + 17L + seq_len(17L)
    twice <- twice + 3 * (1 - colSums(G[middle, , drop = FALSE]))
  }
  scores <- exact_scores_all(exact_decimals(d$y, 1), d$b)
  old <- options("riposte.batch_entries")
  on.exit(options(old))
  # A mistake on a redraw need not change the final p-value. Inspect
  # all eight columns just before riposte takes the minimum in each row.
  # With older testthat we can still check the public results.
  record <- utils::packageVersion("testthat") >= "3.2.0"
  if (record) {
    observed <- sampler_record_batches()
    original <- riposte_minp_smallest
    capture <- function(logP, pvalue, quadratic, df) {
      observed$components <- exp(logP)
      original(logP, pvalue, quadratic, df)
    }
    testthat::local_mocked_bindings(riposte_minp_smallest = capture, .package = "riposte")
  }
  for (rule in c("randomization", "midp")) {
    P <- exact_member_p(scores, d$b, G, rule)
    P <- cbind(P, block_cosine = exact_pvalues(twice, "greater", rule))
    # Reordering redraws can leave the combined p-value unchanged.
    # Compare the actual columns too, including the short final batch.
    for (width in c(1L, 7L, 39L)) {
      options(riposte.batch_entries = nrow(d) * width)
      if (record) {
        observed$batches <- list()
        observed$components <- NULL
      }
      fit <- riposte_test(
        y ~ z | b, pupils, clusters = "school", decimals = 1, sampler = sampler,
        nresample = 38L, seed = 719L,
        minp = riposte_minp_control(pvalue = rule, block = list(cosine = riposte_cosine))
      )
      expect_identical(.Random.seed, end)
      expect_equal(fit$nresample, 38L)
      if (record) {
        batches <- split(seq_len(ncol(G)), ceiling(seq_len(ncol(G)) / width))
        actual <- vapply(observed$batches, ncol, integer(1))
        expect_identical(actual, unname(lengths(batches)))
        expect_identical(unname(do.call(cbind, observed$batches)), unname(G))
        expect_equal(observed$components, P, tolerance = 1e-14)
      }
      expect_equal(fit$component_p, P[1, ], tolerance = 1e-14)
      expect_equal(fit$statistic, min(P[1, ]), tolerance = 1e-14)
      expect_identical(fit$p.value, exact_minp_p(P))
    }
  }
}

test_that("riposte redraws give the same eight components across batch sizes", {
  check_cosine_sampling("riposte")
  check_cosine_sampling("riposte", outside = TRUE)
})

test_that("fastRI redraws give the same eight components across batch sizes", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  check_cosine_sampling("fastRI")
  check_cosine_sampling("fastRI", outside = TRUE)
})

test_that("a user score named cosine still uses the user's formula", {
  d <- cosine_schools()
  # Treat the two lowest ranks here so that using cosine in place of
  # raw outcomes changes both the component and the combined p-value.
  d$z[1:4] <- c(1, 1, 0, 0)
  G <- draws_for_seed(d$z, d$b, 38L, 719L)
  scores <- exact_scores_all(exact_decimals(d$y, 1), d$b)
  for (rule in c("randomization", "midp")) {
    P <- exact_member_p(scores, d$b, G, rule, blocks = "raw")
    # Verify that substituting the built-in cosine would fail this test.
    cosine <- exact_pvalues(cosine_twice(G), "greater", rule)
    expect_false(P[1, "block_raw"] == cosine[1])
    expect_false(exact_minp_p(P) == exact_minp_p(cbind(P[, -ncol(P)], cosine)))
    colnames(P)[ncol(P)] <- "block_cosine"
    fit <- riposte_test(
      y ~ z | b, d, decimals = 1, nresample = 38L, seed = 719L,
      minp = riposte_minp_control(pvalue = rule, block = list(cosine = identity))
    )
    expect_equal(fit$component_p, P[1, ], tolerance = 1e-14)
    expect_identical(fit$p.value, exact_minp_p(P))
  }
})
