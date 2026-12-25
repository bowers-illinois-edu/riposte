# A NULL width uses the full matrix as a control. Width 1 isolates
# the observed column. Width 4 can leave a short last batch.
for (input in c("matrix", "enumeration")) {
  widths <- if (input == "matrix") { list(NULL) } else { list(1L, 4L, 32L) }

  test_that(paste(input, "gives 1/21 when only the observed pair maximizes both sums"), {
    y <- c(0.1, 0.3, 0.4, 0.8, 0.9, 1.2, 3.5)
    G <- utils::combn(7, 2, function(pair) { as.numeric(1:7 %in% pair) })
    # Treat the two highest for greater, the two lowest for less.
    # In fastRI's order these are the last and first columns.
    for (side in c("greater", "less")) {
      j <- if (side == "greater") { 21L } else { 1L }
      des <- riposte_read_outcomes(list(y = y, z = G[, j], block = factor(rep(1, 7))))
      for (width in widths) {
        fit <- listed_fit(des, observed_first(G, j), width, alternative = side,
                          representations = riposte_reps_default()[c("raw", "rank")])
        # Half of the one tied pair enters each mid-p. The combined
        # test includes the entire pair. Duplicating it gives 2/22.
        expect_equal(fit$component_p, c(raw = 1, rank = 1) / 42, tolerance = 1e-14)
        expect_equal(fit$statistic, 1 / 42, tolerance = 1e-14)
        expect_identical(fit$p.value, 1 / 21)
        # The same pair uniquely maximizes both standardized scores
        # and both Cauchy terms in the direction we requested.
        for (method in c("max", "cauchy")) {
          other <- listed_fit(des, observed_first(G, j), width, statistic = method,
                              alternative = side, representations = riposte_reps_default()[1:2])
          expect_identical(other$p.value, 1 / 21)
        }
      }
    }
  })

  test_that(paste(input, "keeps the fourth assignment when we observed the third"), {
    # Person 3 is farthest from the others. Person 4 has the largest
    # outcome. Their distance sums are 1.9 and 1.3, versus 0.9 for
    # each of the others. Only 3 and 4 achieve the smallest p-value.
    des <- riposte_read_outcomes(list(y = c(0.6, 0.7, 0.1, 0.9),
                                      z = c(0, 0, 1, 0), block = factor(rep(1, 4))))
    G <- observed_first(diag(4), 3L)
    for (rule in c("randomization", "midp")) {
      observed <- if (rule == "midp") { c(7, 1) / 8 } else { c(4, 1) / 4 }
      for (width in widths) {
        fit <- listed_fit(des, G, width, alternative = "greater", minp_pvalue = rule,
                          representations = riposte_reps_default()[c("raw", "mean_dist")])
        expect_equal(unname(fit$component_p), observed, tolerance = 1e-14)
        expect_identical(fit$p.value, 2 / 4)
      }
    }
  })

  test_that(paste(input, "uses the distribution of all 15 school pairs for each component"), {
    d <- listed_schools(FALSE)
    # At CF the quadratic mid-p is 5/30. CD, AF, BC and DE have
    # smaller minima. AD and BE tie CF. Repeating CF also brings
    # AC and DF into the tail, so removing one final hit is too late.
    tails <- c(midp = 7, randomization = 9, asymptotic = 11) / 15
    for (rule in names(tails)) {
      P <- exact_member_p(d$scores, d$block, d$G, rule)
      # The independent helper returns log tails on the asymptotic scale.
      if (rule == "asymptotic") { P <- exp(P) }
      expect_identical(exact_minp_p(P), tails[[rule]])
      for (width in widths) {
        fit <- listed_fit(d$des, d$G, width, minp_pvalue = rule)
        expect_equal(fit$component_p, P[1, ], tolerance = 1e-13)
        expect_equal(fit$statistic, min(P[1, ]), tolerance = 1e-13)
        expect_identical(fit$p.value, tails[[rule]])
      }
    }
  })

  test_that(paste(input, "combines rank and cosine for the same pair of schools"), {
    d <- listed_schools(TRUE)
    # Observe CD, the highest school in district 1 and the lowest in
    # district 2. The centered ranks cancel. Six of nine absolute sums
    # are larger. Three tie at zero. The cosine is largest on all four
    # endpoint pairs. Rank alone would give 9/9 instead of 4/9.
    j <- which(d$G[3, ] == 1 & d$G[4, ] == 1)
    G <- observed_first(d$G, j)
    d$des$z <- G[, 1]
    for (width in widths) {
      fit <- listed_fit(d$des, G, width, representations = list(rank = riposte_rank),
                        minp_quadratic = FALSE, minp_block = list(cosine = riposte_cosine))
      expect_equal(fit$component_p, c(rank = 7.5, block_cosine = 2) / 9, tolerance = 1e-14)
      expect_equal(fit$statistic, 2 / 9, tolerance = 1e-14)
      expect_identical(fit$p.value, 4 / 9)
    }
  })

  test_that(paste(input, "counts the four tied endpoint pairs across batches for cosine"), {
    d <- listed_schools(TRUE)
    # One treated school in each district of three. A low or high
    # rank adds 3/2 to the cosine statistic, a middle rank adds zero.
    # The two highest and the two lowest tie for the observed minimum.
    # Only the two middle schools give a smaller minimum.
    for (rule in c("randomization", "midp", "asymptotic")) {
      for (width in widths) {
        fit <- listed_fit(d$des, d$G, width, minp_pvalue = rule,
                          minp_block = list(cosine = riposte_cosine))
        cosine <- switch(rule, randomization = 4 / 9, midp = 2 / 9,
                         asymptotic = stats::pchisq(3, 2, lower.tail = FALSE))
        expect_equal(fit$component_p[["block_cosine"]], cosine, tolerance = 1e-13)
        expect_identical(fit$p.value, 3 / 9)
      }
    }
  })
}
