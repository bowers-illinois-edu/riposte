# Requests for enumeration must never silently draw a sample or
# fall through to a different test.
test_that("batch_size is named and applies only to enumeration", {
  args <- formals(riposte_test)
  expect_true("batch_size" %in% names(args))
  if ("batch_size" %in% names(args)) {
    expect_gt(match("batch_size", names(args)), match("...", names(args)))
    expect_null(args$batch_size)
  }
  d <- data.frame(y = c(.1, .2, .4, .8), z = c(1, 0, 1, 0))
  for (engine in c("permute", "asymptotic", "saddlepoint")) {
    expect_error(riposte_test(y ~ z, d, statistic = "quadratic", engine = engine,
                              nresample = 19L, batch_size = 2L), "batch_size")
  }
})

test_that("the existing default still samples even when all assignments would fit", {
  # We have six possible assignments. With this seed, 19 random
  # draws plus the observation give 8/20. Enumeration gives 4/6.
  d <- data.frame(y = c(.1, .2, .4, .8), z = c(1, 1, 0, 0))
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(719)
  G <- cbind(d$z, replicate(19L, {
    as.numeric(1:4 %in% sample.int(4, 2))
  }))
  end <- .Random.seed
  block <- factor(rep(1, 4))
  scores <- exact_scores_all(exact_decimals(d$y, 1), block)
  expected <- exact_minp_p(exact_member_p(scores, block, G))
  expect_identical(expected, 8 / 20)
  original <- riposte_test(y ~ z, d, nresample = 19L, seed = 719)
  expect_identical(.Random.seed, end)
  expect_identical(original$p.value, expected)
  explicit <- riposte_test(y ~ z, d, engine = "permute", sampler = "riposte",
                           nresample = 19L, seed = 719)
  expect_identical(original$engine, "permute")
  expect_equal(original$nresample, 19)
  expect_false(isTRUE(original$enumerated))
  expect_identical(original$p.value, explicit$p.value)
  expect_identical(.Random.seed, end)

  # As in test-fastri-release.R, also run in isolated sessions with
  # fastRI absent and with a release that predates enumeration.
  if (!requireNamespace("fastRI", quietly = TRUE) ||
      packageVersion("fastRI") < "0.2.2") {
    expect_error(riposte_test(y ~ z, d, engine = "enumerate"), "fastRI 0[.]2[.]2")
    expect_identical(.Random.seed, end)
  } else {
    full <- riposte_test(y ~ z, d, engine = "enumerate")
    expect_identical(full$p.value, 4 / 6)
    expect_identical(.Random.seed, end)
  }
})

test_that("incompatible arguments stop before changing the random seed", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  # Valid pairs would allow the sensitivity tests to run if riposte
  # switched to them before checking the requested engine.
  d <- data.frame(y = c(.1, .3, .2, .5, .6, .9), z = rep(0:1, 3),
                  b = rep(1:3, each = 2), x = 1:6)
  base <- list(formula = y ~ z | b, data = d, engine = "enumerate")
  # Explicitly passing the defaults for Monte Carlo also conflicts.
  invalid <- list(list(nresample = 1999L), list(nresample = 9L),
                  list(sampler = "riposte"), list(sampler = "fastRI"),
                  list(seed = 123), list(adjust = ~ x), list(gamma = 1),
                  list(statistic = "adaptive"))
  set.seed(719)
  before <- .Random.seed
  for (arg in invalid) {
    reason <- if (names(arg) == "statistic") { "adaptive" } else { names(arg) }
    expect_error(do.call(riposte_test, c(base, arg)), reason)
    expect_identical(.Random.seed, before)
  }
})

test_that("enumeration preserves restrictions on one-sided tests", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  d <- data.frame(y = c(.1, .2, .4, .8), z = c(1, 0, 1, 0))
  for (method in c("quadratic", "screen", "hybrid")) {
    expect_error(riposte_test(y ~ z, d, engine = "enumerate",
                              alternative = "less", statistic = method),
                 "one-sided|two.sided|alternative")
  }
  for (control in list(riposte_minp_control(quadratic = TRUE),
                       riposte_minp_control(block = "rank"))) {
    expect_error(riposte_test(y ~ z, d, engine = "enumerate",
                              alternative = "greater", minp = control),
                 "one-sided|two.sided|alternative")
  }
})

test_that("invalid batch widths and fastRI limits do not trigger sampling", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  set.seed(719)
  before <- .Random.seed
  d <- data.frame(y = (1:20) / 10, z = rep(0:1, 10))
  for (bad in list(0, -1, 1.5, Inf, NA_real_, "4", c(1, 2))) {
    expect_error(riposte_test(y ~ z, d[1:6, ], engine = "enumerate",
                              batch_size = bad), "batch_size")
  }
  # Choosing 10 of 20 requires 184756 assignments.
  expect_error(riposte_test(y ~ z, d, engine = "enumerate", batch_size = 1L),
               "max_assignments")
  # Treat one person. The label count is n^2. Even with tiny
  # batches 7100^2 exceeds 50 million labels. At 3000 the full
  # matrix would need 72 million bytes, more than 64 MiB.
  one <- function(n, width) {
    d <- data.frame(y = seq_len(n) / 10, z = seq_len(n) == n)
    riposte_test(y ~ z, d, engine = "enumerate", batch_size = width,
                 representations = list(raw = identity), statistic = "max",
                 alternative = "greater")
  }
  expect_error(one(7100, 1L), "max_labels")
  expect_error(one(3000, 3000L), "max_batch_bytes")
  expect_identical(.Random.seed, before)
  expect_identical(one(3000, 256L)$p.value, 1 / 3000)
})

test_that("riposte forwards the requested width and bounds the default batch", {
  skip_if_not_installed("fastRI", minimum_version = "0.2.2")
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  # Observe actual columns returned so silently ignoring batch_size
  # cannot pass just because the p-value is invariant to batching.
  factory <- fastRI::exact_assignment_batches
  sizes <- integer()
  observe <- function(...) {
    draw <- factory(...)
    function(...) {
      G <- draw(...)
      if (!is.null(G)) { sizes <<- c(sizes, ncol(G)) }
      G
    }
  }
  testthat::local_mocked_bindings(exact_assignment_batches = observe, .package = "fastRI")
  run <- function(n, m, width = NULL) {
    sizes <<- integer()
    d <- data.frame(y = seq_len(n) / 10, z = seq_len(n) <= m)
    fit <- riposte_test(y ~ z, d, engine = "enumerate", batch_size = width,
                        representations = list(raw = identity), statistic = "max",
                        alternative = "less", seed = NULL)
    expect_identical(fit$p.value, 1 / choose(n, m))
    sizes
  }
  # 14 choose 7 = 3432. For 1250 people the one-million-label
  # target reduces the default to 800 columns.
  expect_equal(run(14, 7), c(1024, 1024, 1024, 360))
  expect_equal(run(1250, 1), c(800, 450))
  expect_equal(run(7, 2, 4L), c(4, 4, 4, 4, 4, 1))
})
