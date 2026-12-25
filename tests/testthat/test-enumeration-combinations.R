# For each method we can calculate a reference answer with the existing
# independent helpers. Keep the observed pair first in the reference.
for (input in c("matrix", "enumeration")) {
  widths <- if (input == "matrix") { list(NULL) } else { list(1L, 4L, 32L) }

  test_that(paste(input, "preserves the six combinations under both school designs"), {
    for (blocked in c(FALSE, TRUE)) {
      d <- listed_schools(blocked)
      expect_equal(d$des$y, c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3))
      # The six marginal mid-p values enter the Cauchy average. For
      # hybrid and two-sided min-p we also include the quadratic.
      seven <- exact_member_p(d$scores, d$block, d$G)
      q <- exact_quadratic(d$scores, d$block, d$G)
      maximum <- exact_max(d$scores, d$block, d$G)
      cauchy <- exact_cauchy_p(seven[, 1:6])
      hybrid <- exact_cauchy_p(seven)
      for (width in widths) {
        check <- function(method, p, value, chosen = method,
                          screen = riposte_screen_control()) {
          fit <- listed_fit(d$des, d$G, width, statistic = method, screen = screen)
          expect_identical(fit$combination, chosen)
          expect_identical(fit$p.value, p, label = paste(method, blocked, width))
          expect_equal(fit$statistic, value, tolerance = 1e-12)
          fit
        }
        check("max", maximum$p.value, maximum$statistic)
        check("cauchy", cauchy$p.value, cauchy$statistic)
        quadratic <- check("quadratic", share_at_least_first(q$q), as.numeric(q$q[1]))
        expect_equal(quadratic$df, length(q$kept))
        fit <- check("hybrid", hybrid$p.value, hybrid$statistic)
        expect_equal(fit$component_p, seven[1, ], tolerance = 1e-14)
        fit <- check("minp", exact_minp_p(seven), min(seven[1, ]))
        expect_equal(fit$component_p, seven[1, ], tolerance = 1e-14)

        # Check both choices. At full shrinkage we sum the squared
        # standardized departures. At a threshold of one the correlated
        # scores lead to the Cauchy combination.
        diagonal <- Reduce(`+`, exact_squares(d$scores, d$block, d$G))
        check("screen", share_at_least_first(diagonal), as.numeric(diagonal[1]),
              "quadratic", riposte_screen_control(lambda = 1))
        check("screen", cauchy$p.value, cauchy$statistic,
              "cauchy", riposte_screen_control("threshold", 1))
        # The default shrinkage differs from the unmodified quadratic.
        # These values are from replaying the full matrices in riposte.
        shrunk <- listed_fit(d$des, d$G, width, statistic = "screen")
        expected <- if (blocked) { 3 / 9 } else { 8 / 15 }
        expect_identical(shrunk$p.value, expected)
      }
    }
  })

  test_that(paste(input, "gives 1 when all assignments tie on the combined statistic"), {
    # The raw sum varies, but both assignments are equally far from
    # its null mean. The mid-p is 1/2 and the final p-value is 1.
    des <- riposte_read_outcomes(list(y = c(.2, .7), z = c(1, 0), block = factor(c(1, 1))))
    for (width in widths) {
      fit <- listed_fit(des, diag(2), width, representations = riposte_reps_default()["raw"])
      expect_equal(fit$component_p, c(raw = .5, quadratic = .5), tolerance = 1e-14)
      expect_identical(fit$p.value, 1)
    }
  })

  test_that(paste(input, "retains different assignments tied at both extremes"), {
    # Treat the lower outcome in each pair. Treating both higher
    # outcomes ties the observed two-sided statistic. The other two
    # assignments give zero. The last two blocks have no randomization.
    block <- addNA(factor(c(1, 1, NA, NA, 3, 3, 4, 4)))
    G <- rbind(diag(2)[, c(1, 2, 1, 2)], diag(2)[, c(1, 1, 2, 2)],
               rep(1, 4), rep(1, 4), rep(0, 4), rep(0, 4))
    des <- riposte_read_outcomes(list(y = c(.1, .3, 1.1, 1.3, 2, 3, 4, 5),
                                      z = G[, 1], block = block))
    for (width in widths) {
      fit <- listed_fit(des, G, width, representations = riposte_reps_default()[1:2])
      expect_equal(fit$component_p, c(raw = 1, rank = 1, quadratic = 1) / 4,
                   tolerance = 1e-14)
      expect_identical(fit$p.value, 2 / 4)
    }
  })
}
