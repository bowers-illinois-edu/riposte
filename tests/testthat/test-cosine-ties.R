# One person receives treatment in each block. L, M and H mean the low,
# middle and high outcome. All six outcomes differ. The ties we need to
# preserve arise when we square the cosine scores.
cosine_nine_assignments <- function(rule) {
  y <- c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3)
  block <- factor(rep(1:2, each = 3))
  first <- rep(1:3, times = 3)
  second <- rep(1:3, each = 3)
  G <- rbind(diag(3)[, first], diag(3)[, second])
  ranks <- c("L", "M", "H")
  colnames(G) <- paste0(ranks[first], ranks[second])

  # Pass all nine columns directly to the permutation calculation in
  # riposte_test(). Move the observation to the front without repeating it.
  vapply(colnames(G), function(pair) {
    des <- riposte_read_outcomes(list(y = y, z = G[, pair], block = block))
    fit <- riposte_test_exact(
      des, riposte_reps_default(), observed_first(G, match(pair, colnames(G))),
      "minp", riposte_screen_control(), minp_pvalue = rule,
      minp_quadratic = TRUE, minp_block = list(cosine = riposte_cosine)
    )
    c(cosine = fit$component_p[["block_cosine"]], minimum = fit$statistic,
      combined = fit$p.value)
  }, c(cosine = 0, minimum = 0, combined = 0))
}

# The cosine scores are (a, 0, -a), with a = cos(pi/4). The variance
# within a block is 2*a^2/3, so either endpoint contributes 3/2 to
# the block statistic. Both endpoints together give 3 on four assignments,
# one endpoint gives 3/2 on four, and two middle ranks give 0 on one.
#
# We can also find the combined p-values by hand. Up to scale the raw,
# rank and Huber scores are (-1, 0, 1) after centering. Each centered
# distance score is proportional to (1, -2, 1). Call the treated sums
# of those two triples X and D. They have zero covariance and variances
# 2*(1+0+1)/3 and 2*(1+4+1)/3. The quadratic is Q = 3*X^2/4 + D^2/4.
#
#                        |X|  |D|  Q  cosine   min p * 9   min mid-p * 9
# MM                      0    4   4    0          1             0.5
# LL, HH                  2    2   4    3          2             1
# LH, HL                  0    2   1    3          4             2
# LM, ML, MH, HM          1    1   1    3/2        6             4
#
# For either rule we count ties in full when comparing the minima.
# In this order the cumulative counts are 1, 1+2, 1+2+2 and 1+2+2+4.
# At LH and HL only cosine gives the minimum. Check the minimum too
# because omitting cosine here would leave its ordering unchanged.
cosine_combined <- c(LL = 3, ML = 9, HL = 5, LM = 9, MM = 1,
                     HM = 9, LH = 5, MH = 9, HH = 3) / 9

test_that("the four largest cosine statistics tie in the randomization test", {
  result <- cosine_nine_assignments("randomization")
  expected <- c(LL = 4, ML = 8, HL = 4, LM = 8, MM = 9,
                HM = 8, LH = 4, MH = 8, HH = 4) / 9
  # riposte reports the component p-values after taking logs and exponentiating.
  expect_equal(result["cosine", ], expected, tolerance = 1e-14)
  expect_equal(result["minimum", c("LH", "HL")], c(LH = 4, HL = 4) / 9,
               tolerance = 1e-14)
  expect_equal(result["combined", ], cosine_combined, tolerance = 0)
})

test_that("mid-p gives half credit to every tied cosine statistic", {
  result <- cosine_nine_assignments("midp")
  # Half of four, four plus half of four, or eight plus half of one.
  expected <- c(LL = 2, ML = 6, HL = 2, LM = 6, MM = 8.5,
                HM = 6, LH = 2, MH = 6, HH = 2) / 9
  expect_equal(result["cosine", ], expected, tolerance = 1e-14)
  expect_equal(result["minimum", c("LH", "HL")], c(LH = 2, HL = 2) / 9,
               tolerance = 1e-14)
  expect_equal(result["combined", ], cosine_combined, tolerance = 0)
})

test_that("the paper's chi-square scale keeps the two-block cosine statistic", {
  result <- cosine_nine_assignments("asymptotic")
  # With two degrees of freedom the upper tail at t is exp(-t/2).
  stat <- c(LL = 3, ML = 1.5, HL = 3, LM = 1.5, MM = 0,
            HM = 1.5, LH = 3, MH = 1.5, HH = 3)
  expect_equal(result["cosine", ], exp(-stat / 2), tolerance = 1e-14)
  expect_equal(result["minimum", c("LH", "HL")], c(LH = 1, HL = 1) * exp(-3 / 2),
               tolerance = 1e-14)
  expect_equal(result["combined", ], cosine_combined, tolerance = 0)
})

test_that("riposte_test counts reflected ranks and midranks on repeated draws", {
  # Treat the highest outcome in each block. The first block has four
  # distinct ranks. In the second, ties give midranks 1.5, 1.5, 3, 4.5, 4.5.
  # In each block the lowest and highest scores have equal magnitude.
  d <- data.frame(y = c(1.1, 1.4, 1.7, 2.1, 3.2, 3.2, 3.9, 4.1, 4.1),
                  z = c(0, 0, 0, 1, 0, 0, 0, 0, 1),
                  b = factor(rep(1:2, c(4, 5))))
  G <- draws_for_seed(d$z, d$b, nresample = 199, seed = 17)
  # The maximum requires an endpoint in both blocks. Count the observation
  # and every redraw that attains it, including any repeated assignments.
  largest <- (G[1, ] + G[4, ] == 1) & (G[7, ] == 0)
  fit <- riposte_test(y ~ z | b, d, nresample = 199, seed = 17,
                      minp = riposte_minp_control(
                        pvalue = "randomization", block = list(cosine = riposte_cosine)
                      ))
  expect_equal(fit$component_p[["block_cosine"]], mean(largest), tolerance = 1e-14)

  # Ordinary ranks give the same endpoint ordering here. The chi-square
  # tail distinguishes the magnitudes. In block one the squared cosine
  # at rank 4 is (3 + sqrt(5))/8 and the mean square is 3/8. In block
  # two four of the five scores have the same nonzero magnitude.
  scaled <- riposte_test(y ~ z | b, d, nresample = 199, seed = 17,
                         minp = riposte_minp_control(
                           pvalue = "asymptotic", block = list(cosine = riposte_cosine)
                         ))
  stat <- (3 + sqrt(5)) / 3 + 5 / 4
  expect_equal(scaled$component_p[["block_cosine"]], exp(-stat / 2), tolerance = 1e-14)
})

test_that("different pairs of treated ranks can have equal cosine sums", {
  # Treat two of eleven in one block and one of two in the other.
  # The two-person block contributes 1 either way. The other angles
  # are 15, 30, ..., 165 degrees. We have
  # cos(15) - cos(45) = 2*sin(30)*sin(15) = cos(75).
  # So (1,9) and (5,6) have the same sum. Reflecting each rank r to
  # 12-r gives two more pairs with the same squared sum.
  #
  # Of the 55 pairs, which have absolute sum below cos(75)?
  # A pair containing the middle rank or two scores of the same sign
  # cannot qualify. The positive magnitudes in order are approximately
  # 0.966, 0.866, 0.707, 0.500, 0.259. Only equal or adjacent magnitudes
  # differ by less than cos(75). The closest nonadjacent pair ties by
  # the identity above. So 5 + 2*4 pairs fall below the threshold.
  block <- factor(rep(1:2, c(11, 2)))
  y <- c((1:11) / 10, 2.1, 2.2)
  pairs <- utils::combn(11, 2)
  treated <- diag(11)[, pairs[1, ]] + diag(11)[, pairs[2, ]]
  G <- cbind(rbind(treated, 1, 0), rbind(treated, 0, 1))
  expected <- (55 - 5 - 2 * 4) / 55

  for (ranks in list(c(1, 9), c(5, 6), c(3, 11), c(6, 7))) {
    j <- which(pairs[1, ] == ranks[1] & pairs[2, ] == ranks[2])
    des <- riposte_read_outcomes(list(y = y, z = G[, j], block = block))
    fit <- riposte_test_exact(
      des, list(raw = function(y) { y }), observed_first(G, j), "minp",
      riposte_screen_control(), minp_pvalue = "randomization",
      minp_block = list(cosine = riposte_cosine)
    )
    expect_equal(fit$component_p[["block_cosine"]], expected,
                 tolerance = 1e-14, label = sprintf("Ranks %d and %d", ranks[1], ranks[2]))
  }
})
