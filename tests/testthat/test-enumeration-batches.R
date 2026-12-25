# These tests check which assignments riposte uses, even when a mistake
# would leave the p-value unchanged. They target only the private path.
skip_if_not_installed("fastRI", minimum_version = "0.2.2")

test_that("riposte scores the observation first and each school assignment once", {
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  d <- listed_schools(TRUE)
  # Use the actual fastRI generator. It returns the observed pair CF
  # alone in the final batch when the width is four.
  factory <- fastRI::exact_assignment_batches
  requests <- integer()
  exhausted <- FALSE
  scored <- list()
  observe <- function(treatment, ..., batch_size) {
    expect_equal(unname(treatment), d$G[, 1])
    expect_true(batch_size <= 4L)
    draw <- factory(treatment, ..., batch_size = batch_size)
    delivered <- 0L
    function(k = batch_size) {
      requests <<- c(requests, k)
      G <- draw(k)
      if (is.null(G)) {
        exhausted <<- TRUE
      } else {
        delivered <<- delivered + ncol(G)
        # Before we hand over the last column, riposte must have
        # scored at least one assignment besides the observation.
        if (delivered == ncol(d$G)) {
          expect_true(sum(vapply(scored, ncol, integer(1))) > 1L)
        }
      }
      G
    }
  }
  testthat::local_mocked_bindings(exact_assignment_batches = observe, .package = "fastRI")

  # The cosine collector sees the same columns as the other scores.
  # The six rows must be schools, even though we started with 12 pupils.
  collect <- riposte_cosine_collector
  record <- function(...) {
    original <- collect(...)
    function(G = NULL) {
      if (!is.null(G)) { scored[[length(scored) + 1L]] <<- G }
      original(G)
    }
  }
  testthat::local_mocked_bindings(riposte_cosine_collector = record, .package = "riposte")
  fit <- listed_fit(d$des, d$G, 4L, minp_block = list(cosine = riposte_cosine))
  expect_true(exhausted)
  expect_true(all(requests > 0 & requests <= 4))
  sizes <- vapply(scored, ncol, integer(1))
  expect_true(all(sizes > 0 & sizes <= 4))
  actual <- unname(do.call(cbind, scored))
  expect_equal(actual[, 1], d$des$z)
  # The relative order of the other columns is immaterial.
  key <- function(G) { sort(apply(G, 2, paste0, collapse = "")) }
  expect_identical(key(actual), key(d$G))
  expect_identical(fit$p.value, 3 / 9)
})

test_that("an incomplete list or a missing or repeated observation is an error", {
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  # One of four people receives treatment. Keep four columns while
  # changing the number of matches, then vary only the number of columns.
  des <- riposte_read_outcomes(list(y = c(.6, .7, .1, .9), z = c(0, 0, 1, 0),
                                    block = factor(rep(1, 4))))
  replay <- function(treatment, ..., batch_size) {
    fastRI::assignment_batches(diag(4)[, people], batch_size)
  }
  testthat::local_mocked_bindings(exact_assignment_batches = replay, .package = "fastRI")
  # The replay itself must work before we use it to simulate failures.
  # Check the observed maximum against the four possible choices.
  people <- 1:4
  valid <- riposte_test_enumerated(des, riposte_reps_default(), "max",
                                   riposte_screen_control(), batch_size = 2L)
  scores <- exact_scores_all(exact_decimals(des$y, 1), des$block)
  reference <- exact_max(scores, des$block, observed_first(diag(4), 3L))
  expect_identical(valid$p.value, reference$p.value)
  expect_identical(valid$p.value, 1 / 4)
  for (people in list(c(1, 2, 4, 4), c(1, 3, 3, 4), c(1, 2, 3), c(1, 2, 3, 4, 4))) {
    expect_error(riposte_test_enumerated(des, riposte_reps_default(), "max",
                                         riposte_screen_control(), batch_size = 2L),
                 "assignment|observation")
  }
})

test_that("an exact request never becomes a sample when fastRI refuses the design", {
  # Choosing 10 of 20 gives 184756 assignments, above the default 100000.
  des <- riposte_read_outcomes(list(y = (1:20) / 10, z = rep(0:1, 10),
                                    block = factor(rep(1, 20))))
  before <- get0(".Random.seed", envir = .GlobalEnv)
  expect_error(riposte_test_enumerated(des, riposte_reps_default(), "max",
                                       riposte_screen_control(), batch_size = 4L),
               "max_assignments")
  expect_identical(get0(".Random.seed", envir = .GlobalEnv), before)
})

test_that("one possible assignment cannot support a randomization test", {
  des <- riposte_read_outcomes(list(y = c(.1, .3, .4, .5), z = c(1, 1, 0, 0),
                                    block = factor(c(1, 1, 2, 2))))
  expect_error(riposte_test_enumerated(des, riposte_reps_default(), "max",
                                       riposte_screen_control(), batch_size = 1L),
               "no block|no within-block|nothing to test")
})

test_that("a constant outcome still leaves no score to test", {
  des <- riposte_read_outcomes(list(y = rep(1.4, 4), z = c(1, 1, 0, 0),
                                    block = factor(rep(1, 4))))
  expect_error(riposte_test_enumerated(des, riposte_reps_default(), "max",
                                       riposte_screen_control(), batch_size = 1L),
               "constant|nothing to test")
})
