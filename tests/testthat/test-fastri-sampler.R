# Reproduce the draws separately from the public call. A seed alone
# does not identify the same assignments in the two packages.
sampler_study <- function() {
  # Interleaved blocks with a pair, unequal fractions, two fixed blocks
  # and tied outcomes. Keep both fixed blocks out of the randomization.
  data.frame(
    y = c(.1,.2,.3,.4,.4,.6,.8,.9,1.2,2,2,3,4,7,5,5),
    z = c(1,1,0,0,1,0,0,1,1,0,1,0,0,1,1,1),
    b = factor(c(1,2,5,1,2,3,5,2,3,4,4,2,3,3,6,6))
  )
}

sampler_columns <- function(d, B, seed) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  draw <- fastRI::blocked_randomization_batches(
    d$z, d$b, B, batch_size = B, sampler = "cpp_smaller"
  )
  cbind(d$z, draw(), deparse.level = 0)
}

# Observe the actual matrices at the point of scoring. Reordering
# the random columns could leave p-values and the RNG state unchanged.
sampler_record_batches <- function() {
  observed <- new.env(parent = emptyenv())
  observed$batches <- list()
  original <- riposte_over_draws
  record <- function(z, block, nresample, fun, ...) {
    original(z, block, nresample, function(batch) {
      observed$batches[[length(observed$batches) + 1L]] <- batch
      fun(batch)
    }, ...)
  }
  testthat::local_mocked_bindings(riposte_over_draws = record, .package = "riposte",
                                  .env = parent.frame())
  observed
}

# Use the test helpers that calculate the six scores and quadratic
# from their definitions, independently of riposte's implementation.
expect_sampler_fit <- function(fit, P) {
  expect_identical(fit$engine, "permute")
  expect_identical(fit$combination, "minp")
  expect_equal(fit$nresample, nrow(P) - 1L)
  expect_equal(fit$component_p, P[1, ], tolerance = 1e-14)
  expect_equal(fit$statistic, min(P[1, ]), tolerance = 1e-14)
  expect_identical(fit$p.value, exact_minp_p(P))
}

test_that("omitting the sampler preserves riposte's original draws", {
  d <- sampler_study()
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(719)
  # Reproduce riposte 3bca5ca. Even sampling a whole treated block
  # consumes random numbers and can change the next assignment.
  rows <- split(seq_len(nrow(d)), d$b)
  G <- cbind(d$z, replicate(37L, {
    z <- numeric(nrow(d))
    for (ix in rows) {
      k <- sum(d$z[ix])
      if (k > 0) { z[ix[sample.int(length(ix), k)]] <- 1 }
    }
    z
  }), deparse.level = 0)
  end <- .Random.seed
  P <- exact_member_p(exact_scores_all(exact_decimals(d$y, 2), d$b), d$b, G)
  RNGkind("Mersenne-Twister")
  original <- riposte_test(y ~ z | b, d, seed = 719, nresample = 37, decimals = 2)
  expect_identical(.Random.seed, end)
  expect_sampler_fit(original, P)
  RNGkind("Mersenne-Twister")
  explicit <- riposte_test(y ~ z | b, d, seed = 719, nresample = 37,
                           decimals = 2, sampler = "riposte")
  expect_identical(.Random.seed, end)
  expect_sampler_fit(explicit, P)
})

test_that("all seven p-values use the same fastRI draws at every batch size", {
  skip_if_not_installed("fastRI", minimum_version = "0.0.0.9007")
  old <- options("riposte.batch_entries")
  on.exit(options(old))
  d <- sampler_study()
  for (blocked in c(TRUE, FALSE)) {
    if (!blocked) { d$b <- factor(rep(1L, nrow(d))) }
    G <- sampler_columns(d, 37L, 719L)
    end <- .Random.seed
    scores <- exact_scores_all(exact_decimals(d$y, 2), d$b)
    P <- exact_member_p(scores, d$b, G)
    expect_equal(ncol(P), 7L)
    # Width one puts the observation alone in its batch. Width five
    # leaves a short last batch. Width 38 includes every column.
    for (width in c(1L, 5L, 38L)) {
      options(riposte.batch_entries = nrow(d) * width)
      f <- if (blocked) { y ~ z | b } else { y ~ z }
      RNGkind("Mersenne-Twister")
      fit <- riposte_test(f, d, sampler = "fastRI", nresample = 37,
                          decimals = 2, seed = 719)
      expect_identical(.Random.seed, end)
      expect_sampler_fit(fit, P)
      expect_identical(fit$sampler, "fastRI")
      expect_output(print(fit), "fastRI.*cpp_smaller")
    }
  }
})

test_that("one-sided minimum-p includes repeated observations and all outer ties", {
  skip_if_not_installed("fastRI", minimum_version = "0.0.0.9007")
  d <- data.frame(y = c(1, 0), z = c(1, 0), b = factor(c(1, 1)))
  # For this seed the two samplers give different numbers of ties.
  G <- sampler_columns(d, 30L, 719L)
  end <- .Random.seed
  hits <- sum(G[1, ])
  expect_true(hits > 1L && hits < ncol(G))
  # With one raw score the component mid-p gives half weight to
  # ties at the maximum. The combined test gives them full weight.
  RNGkind("Mersenne-Twister")
  fit <- riposte_test(y ~ z, d, sampler = "fastRI", alternative = "greater",
                      representations = list(raw = identity), nresample = 30, seed = 719)
  expect_identical(.Random.seed, end)
  expect_equal(fit$component_p, c(raw = hits / 62), tolerance = 1e-14)
  expect_identical(fit$p.value, hits / 31)
})

test_that("unequal clusters receive treatment together within blocks", {
  skip_if_not_installed("fastRI", minimum_version = "0.0.0.9007")
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  # Each row of d represents a school. Expand it to one row per pupil
  # with different outcomes whose mean is the recorded school outcome.
  d <- sampler_study()
  sizes <- rep(2:5, 4)
  school <- rep(seq_len(nrow(d)), sizes)
  pupils <- d[school, ]
  pupils$school <- school
  pupils$y <- pupils$y + (2 * sequence(sizes) - sizes[school] - 1) / 100
  G <- sampler_columns(d, 41L, 602L)
  end <- .Random.seed
  scores <- exact_scores_all(exact_decimals(d$y, 2), d$b)
  P <- exact_member_p(scores, d$b, G, rule = "randomization", blocks = "rank")
  observed <- sampler_record_batches()
  RNGkind("Mersenne-Twister")
  fit <- riposte_test(y ~ z | b, pupils, clusters = "school", seed = 602,
                      nresample = 41, decimals = 2, sampler = "fastRI",
                      minp = riposte_minp_control(pvalue = "randomization", block = "rank"))
  expect_identical(.Random.seed, end)
  expect_equal(fit$n_clusters, nrow(d))
  actual <- do.call(cbind, observed$batches)
  expect_identical(unname(actual), unname(G))
  totals <- rowsum(actual, d$b)
  expect_true(all(totals == rowsum(matrix(d$z), d$b)[, 1]))
  expect_sampler_fit(fit, P)
})

test_that("an unrecognized or inapplicable sampler never silently changes the test", {
  d <- sampler_study()
  for (bad in list("fast", "other", NA_character_, c("fastRI", "riposte"))) {
    expect_error(riposte_test(y ~ z | b, d, sampler = bad, nresample = 7), "sampler")
  }
  for (args in list(list(engine = "asymptotic"), list(engine = "saddlepoint"),
                    list(adjust = ~ y), list(statistic = "max"), list(gamma = 1))) {
    # An error from an unrelated calculation should fail just this case.
    call <- c(list(formula = y ~ z | b, data = d, sampler = "fastRI",
                   nresample = 7), args)
    msg <- tryCatch({
      do.call(riposte_test, call)
      ""
    }, error = conditionMessage)
    expect_match(msg, "sampler")
    # A dependency error alone would also mention the sampler.
    expect_match(msg, names(args)[1L], fixed = TRUE)
  }
})

test_that("riposte scores the observed assignment first and streams the rest", {
  skip_if_not_installed("fastRI", minimum_version = "0.0.0.9007")
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  # A 60-person block with a control minority exercises the fastRI
  # choice of controls. Append a pair to distinguish the two generators.
  d <- data.frame(y = seq_len(62) %% 13, z = c(rep(1:0, c(55, 5)), 0, 1),
                  b = factor(rep(1:2, c(60, 2))))
  G <- sampler_columns(d, 12L, 45L)
  old <- options(riposte.batch_entries = 5L * nrow(d))
  on.exit(options(old))
  observed <- sampler_record_batches()
  # Splitting a precomputed matrix into smaller pieces would give
  # the right results but still allocate all the columns up front.
  requests <- integer()
  methods <- character()
  factory <- fastRI::blocked_randomization_batches
  watch <- function(treatment, strata, nperm, batch_size, storage = "double",
                    sampler = "R") {
    methods <<- c(methods, sampler)
    draw <- factory(treatment, strata, nperm, batch_size, storage, sampler)
    function(k = batch_size) {
      requests <<- c(requests, as.integer(k))
      draw(k)
    }
  }
  testthat::local_mocked_bindings(blocked_randomization_batches = watch,
                                  .package = "fastRI")
  RNGkind("Mersenne-Twister")
  riposte_test(y ~ z | b, d, seed = 45, nresample = 12, sampler = "fastRI")
  expect_identical(methods, "cpp_smaller")
  expect_identical(requests, c(4L, 5L, 3L))
  seen <- observed$batches
  expect_identical(vapply(seen, ncol, integer(1)), c(5L, 5L, 3L))
  expect_identical(unname(do.call(cbind, seen)), unname(G))
})
