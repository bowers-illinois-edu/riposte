# These examples came from the independent reviews of the cosine calculation.
test_that("cosine and distance give the same chi-square tail at 9/2", {
  # Treat one person in each of three blocks of three. For cosine the
  # endpoint contributes 3/2 and the middle rank contributes zero. The centered
  # distance scores are proportional to (1,-2,1), so their contributions
  # are (1/2,2,1/2). Three endpoints for cosine and one for distance
  # therefore give the same upper tail at 9/2 on three degrees of freedom.
  block <- factor(rep(1:3, each = 3))
  draws <- expand.grid(a = 1:3, b = 1:3, c = 1:3)
  G <- rbind(diag(3)[, draws$a], diag(3)[, draws$b], diag(3)[, draws$c])
  obs <- with(draws, c(which(a == 2 & b == 2 & c == 1),
                       which(a == 3 & b == 1 & c == 1)))

  # The chi-square tail is about 0.212. With raw scores (-1,0,1) the
  # variance across three blocks is 2. Absolute sums of 2 or 3 qualify
  # (two-sided normal p <= 0.158). Absolute sums of 0 or 1 do not.
  # Distance qualifies with zero or one endpoint, cosine with three.
  # Among assignments with two endpoints only two of the same sign qualify.
  expected <- (1 + 3 * 2 + 2^3 + 3 * 2) / 27
  for (j in obs) {
    des <- riposte_read_outcomes(list(y = rep(1:3, 3), z = G[, j], block = block))
    fit <- riposte_test_exact(
      des, list(raw = identity), observed_first(G, j), "minp",
      riposte_screen_control(), minp_pvalue = "asymptotic",
      minp_block = list(cos = riposte_cosine, dist = riposte_mean_dist)
    )
    expect_equal(fit$p.value, expected, tolerance = 0)
  }
})

test_that("cosine uses the means of the recorded outcomes to rank schools", {
  # The first three schools have means 1, 1 + 1.5e-16 and 1. The other
  # two schools tie. Converting the means to R numbers before ranking can
  # erase the difference. Only treating school 2 gives the largest square
  # because the first three centered scores are proportional to (1,-2,1).
  z <- c(0, 1, 0, 1, 0)
  block <- factor(c(1, 1, 1, 2, 2))
  d <- data.frame(y = c(2, 0, 2, 3e-16, 2, 0, 2, 0, 2, 0),
                  school = rep(1:5, each = 2), z = rep(z, each = 2),
                  b = rep(block, each = 2))
  draws <- draws_for_seed(z, block, nresample = 99, seed = 8)
  fit <- riposte_test(
    y ~ z | b, d, clusters = "school", representations = list(raw = identity),
    nresample = 99, seed = 8,
    minp = riposte_minp_control(pvalue = "randomization", quadratic = FALSE,
                               block = list(cosine = riposte_cosine))
  )
  expect_equal(fit$component_p[["block_cosine"]], mean(draws[2, ]), tolerance = 1e-14)
})

test_that("reflected selections still tie in a large block", {
  # At this size a pasted list of ranks exceeds R's limit on variable
  # names. Reflecting all ranks reverses the sign of the cosine sum.
  # The two selections share the middle rank, so they are not complements.
  n <- 4095L
  block <- factor(rep(1:2, c(n, 2)))
  G <- matrix(0, n + 2, 2)
  G[1:2048, 1] <- 1
  G[2048:n, 2] <- 1
  G[n + 1, ] <- 1
  des <- riposte_read_outcomes(list(y = seq_along(block), z = G[, 1], block = block))
  fit <- riposte_test_exact(
    des, list(raw = identity), G, "minp", riposte_screen_control(),
    minp_pvalue = "randomization", minp_block = list(cosine = riposte_cosine)
  )
  expect_equal(fit$component_p[["block_cosine"]], 1)
})
