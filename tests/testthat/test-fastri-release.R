# The default permutation test works without fastRI. For researchers
# who opt in, the GitHub dependency and the installation hint should
# request the same release. Keep supporting existing 0.1.0 installations.
test_that("riposte suggests the released fastRI without requiring it", {
  path <- file.path(getNamespaceInfo(asNamespace("riposte"), "path"), "DESCRIPTION")
  fields <- read.dcf(path, fields = c("Imports", "Suggests", "Remotes"))
  suggests <- trimws(strsplit(fields[1, "Suggests"], ",", fixed = TRUE)[[1]])
  remotes <- trimws(strsplit(fields[1, "Remotes"], ",", fixed = TRUE)[[1]])

  expect_true("fastRI (>= 0.1.0)" %in% suggests)
  expect_false(grepl("fastRI", fields[1, "Imports"], fixed = TRUE))
  expect_identical(grep("/fastRI(@|$)", remotes, value = TRUE),
                   "bowers-illinois-edu/fastRI@v0.1.1")

  # The README is available in the source checkout. R need not install it.
  readme <- test_path("..", "..", "README.md")
  if (file.exists(readme)) {
    command <- 'remotes::install_github("bowers-illinois-edu/fastRI@v0.1.1")'
    expect_true(command %in% readLines(readme, warn = FALSE))
  }
})

# With one representation the combined Cauchy p-value should equal
# the component p-value. The 32 possible assignments have just two
# extremes. We treat the lower score in every pair or the higher
# score in every pair. Measuring in tenths preserves both extremes.
test_that("the two-sided p-value includes both extremes even when their probabilities differ", {
  skip_if_not_installed("fastRI", minimum_version = "0.1.0")
  for (unit in c(1, 0.1)) {
    for (pair in list(1:0, 0:1)) {
      d <- data.frame(y = rep(c(1, 2) * unit, 5), z = rep(pair, 5),
                      b = rep(1:5, each = 2))
      fit <- riposte_test(y ~ z | b, d, representations = list(raw = identity),
                          statistic = "cauchy", engine = "saddlepoint")
      expect_equal(fit$component_p, c(raw = 2 / 32), tolerance = 1e-12)
      expect_equal(fit$p.value, 2 / 32, tolerance = 1e-12)
    }
  }

  # At a mean of 2, both zeros tie with the observed 4 in distance
  # from the mean. Doubling the probability of drawing 4 gives 2/5.
  d <- data.frame(y = c(0, 0, 3, 3, 4), z = c(0, 0, 0, 0, 1))
  fit <- riposte_test(y ~ z, d, representations = list(raw = identity),
                      statistic = "cauchy", engine = "saddlepoint")
  expect_equal(fit$p.value, 3 / 5, tolerance = 1e-12)
})

# We also run this file in separate R sessions without fastRI and
# with 0.0.0.9007. Users can still reproduce their seeded default test.
test_that("only the optional calls require the released fastRI", {
  d <- data.frame(y = c(0, 4, 3, 2, 9, 6), z = rep(0:1, 3))
  ordinary <- riposte_test(y ~ z, d, nresample = 19, seed = 719)
  expect_identical(ordinary$engine, "permute")
  if (!requireNamespace("fastRI", quietly = TRUE) ||
      packageVersion("fastRI") < "0.1.0") {
    hint <- paste("requires fastRI 0.1.0 or later. Install it with",
                  '  remotes::install_github("bowers-illinois-edu/fastRI@v0.1.1")',
                  sep = "\n")
    before <- .Random.seed
    expect_error(riposte_test(y ~ z, d, nresample = 19, seed = 123,
                              sampler = "fastRI"), hint, fixed = TRUE)
    expect_identical(.Random.seed, before)
    for (stat in c("quadratic", "cauchy")) {
      expect_error(riposte_test(y ~ z, d, statistic = stat,
                                representations = list(raw = identity),
                                engine = "saddlepoint"), hint, fixed = TRUE)
    }
  }
})
