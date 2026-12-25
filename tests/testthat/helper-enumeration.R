# The same statistical examples run twice. With a matrix we can check
# the answers today using riposte's existing comparison routines. In
# the other run only riposte knows how to obtain the assignments.
# riposte_test_enumerated is a proposed private entry point after
# parsing the design and, if needed, computing one outcome per school.
listed_fit <- function(des, reference, width, statistic = "minp",
                       representations = riposte_reps_default(),
                       screen = riposte_screen_control(),
                       alternative = "two.sided", minp_pvalue = "midp",
                       minp_quadratic = alternative == "two.sided",
                       minp_block = NULL) {
  args <- list(des = des, representations = representations, statistic = statistic,
               screen = screen, alternative = alternative, minp_pvalue = minp_pvalue,
               minp_quadratic = minp_quadratic, minp_block = minp_block)
  expect_equal(unname(reference[, 1]), des$z)
  if (is.null(width)) {
    return(do.call(riposte_test_exact, c(args, list(draws = reference))))
  }

  testthat::skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  # Enumerating assignments should leave the next random draw alone.
  before <- get0(".Random.seed", envir = .GlobalEnv)
  fit <- do.call(riposte_test_enumerated, c(args, list(batch_size = width)))
  expect_identical(get0(".Random.seed", envir = .GlobalEnv), before)
  expect_equal(fit$n_assignments, ncol(reference))
  fit
}

# Six schools A to F. Their sizes are 1, 2, 3, 3, 1, 2. We treat C
# and F, either out of all six or one per district. The numbers of
# pupils receiving treatment can vary in both experiments.
listed_schools <- function(blocked) {
  y <- c(3.10, 3.18, 3.22, 3.26, 3.31, 3.33,
         2.06, 2.11, 2.13, 2.20, 2.29, 2.31)
  school <- rep(LETTERS[1:6], c(1, 2, 3, 3, 1, 2))
  district <- if (blocked) { rep(1:2, each = 6) } else { rep(1, 12) }
  z <- as.numeric(school %in% c("C", "F"))
  des <- riposte_collapse_clusters(y, z, factor(district), school,
                                   yq = exact_decimals(y, 2))
  # Calculate the expected statistics from the six known means.
  means <- exact_decimals(c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3), 1)
  block <- factor(if (blocked) { c(1, 1, 1, 2, 2, 2) } else { rep(1, 6) })
  if (blocked) {
    # One of A, B, C and independently one of D, E, F.
    G <- rbind(diag(3)[, rep(1:3, 3)], diag(3)[, rep(1:3, each = 3)])
    G <- observed_first(G, 9L)
  } else {
    # In combn order CF follows AB through AF, BC through BF, CD and CE.
    G <- utils::combn(6, 2, function(pair) { as.numeric(1:6 %in% pair) })
    G <- observed_first(G, 12L)
  }
  list(des = des, G = G, block = block, scores = exact_scores_all(means, block))
}
