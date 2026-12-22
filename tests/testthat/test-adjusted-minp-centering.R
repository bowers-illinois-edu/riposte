# These comparisons start from the treated sums R stored after the refits.
# The first row is observed. Each row, including a repeated draw, has equal
# weight in the pooled mean and the final randomization distribution.
adjusted_minp_fit <- function(sums, rule, quadratic = FALSE, alternative = "two.sided") {
  riposte_adjusted_combination(
    sums, "minp", riposte_screen_control(), alternative = alternative,
    minp_pvalue = rule, minp_quadratic = quadratic
  )$result
}

test_that("a single adjusted sum and its quadratic agree on two-sided ties", {
  # The mean is 1 + 2^-53. The two outer sums are both 1 - 2^-53
  # from it. R rounds the mean to 1, which can separate the outer pair.
  # Their mid-p is half of 2/4. Their inclusive p-value is 2/4.
  sums <- cbind(raw = c(2, 2^-52, 1, 1 + 2^-52))
  for (rule in c("midp", "randomization", "asymptotic")) {
    # For the normal approximation the squared standardized departure
    # is 3*a^2 / (2*a^2 + 2*b^2), with a and b the two distances.
    a <- 1 - 2^-53
    b <- 2^-53
    expected <- switch(rule, midp = 1/4, randomization = 2/4,
                       asymptotic = stats::pchisq(3*a^2 / (2*a^2 + 2*b^2),
                                                 df = 1, lower.tail = FALSE))
    for (include in c(FALSE, TRUE)) {
      fit <- adjusted_minp_fit(sums, rule, include)
      label <- paste(rule, "quadratic", include)
      expect_equal(fit$component_p[["raw"]], expected, info = label)
      if (include) {
        expect_equal(fit$component_p[["quadratic"]], expected, info = label)
      }
      expect_equal(fit$p.value, 2/4, tolerance = 0, info = label)
    }
  }
})

test_that("the adjusted min-p compares the smallest p-value at every assignment", {
  # The two outer raw sums occur in rows 1 and 2. For the second
  # representation rows 3 and 4 are the two extremes. So all four
  # minima equal 1/4 for mid-p or 2/4 for the inclusive rule.
  sums <- cbind(raw = c(2, 2^-52, 1, 1 + 2^-52), rank = c(0, 0, 1, -1))
  for (rule in c("midp", "randomization")) {
    minimum <- if (rule == "midp") { 1/4 } else { 2/4 }
    for (i in 1:4) {
      idx <- c(i, setdiff(1:4, i))
      fit <- adjusted_minp_fit(sums[idx, ], rule)
      label <- paste(rule, "observed row", i)
      expect_equal(fit$statistic, minimum, info = label)
      expect_equal(fit$p.value, 1, tolerance = 0, info = label)
    }
  }
})

test_that("rounding the pooled mean does not merge distinct two-sided departures", {
  # The mean is 1 + 2^-56. The first two distances are 1 - 2^-56
  # and 1 - 3*2^-56. Only the observed sum is most extreme.
  sums <- cbind(raw = c(2, 2^-54, 1, 1))
  for (rule in c("midp", "randomization")) {
    fit <- adjusted_minp_fit(sums, rule)
    expected <- if (rule == "midp") { 1/8 } else { 1/4 }
    expect_equal(fit$component_p[["raw"]], expected, info = rule)
    expect_equal(fit$p.value, 1/4, tolerance = 0, info = rule)
  }
})

test_that("one-sided adjusted min-p preserves the ordering of the original sums", {
  # Subtracting a common mean cannot make 0 and 2^-54 equal.
  # The first sum is the unique minimum, or maximum after negation.
  sums <- cbind(raw = c(0, 2^-54, 1, 2))
  for (alt in c("less", "greater")) {
    x <- if (alt == "less") { sums } else { -sums }
    for (rule in c("midp", "randomization")) {
      fit <- adjusted_minp_fit(x, rule, alternative = alt)
      expected <- if (rule == "midp") { 1/8 } else { 1/4 }
      expect_equal(fit$component_p[["raw"]], expected, info = paste(alt, rule))
      expect_equal(fit$p.value, 1/4, tolerance = 0, info = paste(alt, rule))
    }
  }
})

test_that("adjusted min-p ties equally frequent pairs of treated schools", {
  # Observe BC, then draw AD, BC and AD. For each score we have
  # two copies of each value. Both values are equally far from
  # their midpoint, whatever the fitted coefficients. Each mid-p
  # must be 1/2, so all four minima tie.
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  old <- options(riposte.batch_entries = 16L)
  on.exit(options(old), add = TRUE)
  pupils <- data.frame(
    school = rep(LETTERS[1:4], c(2, 3, 4, 6)),
    y = c(1, 1.5, 2, 2.25, 2.5, 2.875, 3.125, 3.375, 3.625,
          5.625, 5.875, 6.125, 6.375, 6.625, 6.875)
  )
  pupils$x <- match(pupils$school, LETTERS) - 1
  pupils$z <- as.numeric(pupils$school %in% c("B", "C"))
  redraw <- function(z, block) {
    expect_equal(z, c(0, 1, 1, 0))
    function(b) {
      expect_equal(b, 3)
      cbind(1 - z, z, 1 - z)
    }
  }
  testthat::local_mocked_bindings(riposte_draw_generator = redraw)
  fit <- riposte_test(y ~ z, pupils, clusters = "school", adjust = ~ x,
                      learner = riposte_ridge_learner(0.5), nresample = 3)
  components <- c(names(riposte_reps_default()), "quadratic")
  expect_setequal(names(fit$component_p), components)
  expect_equal(unname(fit$component_p), rep(1/2, length(components)))
  expect_equal(fit$p.value, 1, tolerance = 0)
})

test_that("other adjusted combinations preserve the same tie for one score", {
  # As in the first test, two of the four rows tie for the largest
  # absolute departure. Standardizing one column preserves this tie.
  # Its mid-p and its quadratic mid-p both equal 1/4, so their
  # Cauchy transforms also tie at the two outer rows.
  sums <- cbind(raw = c(2, 2^-52, 1, 1 + 2^-52))
  for (method in c("cauchy", "hybrid", "max")) {
    fit <- riposte_adjusted_combination(sums, method, riposte_screen_control())$result
    expect_equal(fit$p.value, 2/4, tolerance = 0, info = method)
  }
})

test_that("custom score names stay attached to their adjusted p-values", {
  # In cbind(), deparse.level is an argument. A researcher can also
  # give that name to a score without changing any of its values.
  x <- cbind(raw = c(2, 2^-52, 1, 1 + 2^-52), rank = c(0, 0, 1, -1))
  renamed <- x
  colnames(renamed)[1L] <- "deparse.level"
  for (method in c("minp", "cauchy", "hybrid")) {
    fit <- function(sums) {
      riposte_adjusted_combination(sums, method, riposte_screen_control())$result
    }
    original <- fit(x)
    changed <- fit(renamed)
    field <- if (method == "cauchy") { "component_midp" } else { "component_p" }
    expect_identical(names(changed[[field]])[1L], "deparse.level")
    expect_identical(unname(changed[[field]]), unname(original[[field]]))
    expect_identical(changed$p.value, original$p.value)
  }
})

test_that("adjusted max reports a small departure even if its square rounds to zero", {
  # The mean is zero. The variance rounds to 2/3. Standardizing the
  # first entry preserves its sign for a greater alternative.
  x <- cbind(raw = c(-2^-600, 2^-600, 1, -1))
  fit <- riposte_adjusted_combination(x, "max", riposte_screen_control(), "greater")$result
  expect_equal(fit$statistic / 2^-600, -sqrt(3/2))
  expect_equal(fit$p.value, 3/4)
})
