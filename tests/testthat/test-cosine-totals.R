# We compare the cosine component of min-p directly. Another component can
# give the minimum even when riposte gets the cosine p-value wrong.
# Move each observation to the front without adding it to the draws again.
cosine_component_p <- function(y, block, G, observations, rule) {
  vapply(observations, function(j) {
    des <- riposte_read_outcomes(list(y = y, z = G[, j], block = block))
    fit <- riposte_test_exact(
      des, list(raw = function(y) { y }), observed_first(G, j), "minp",
      riposte_screen_control(), minp_pvalue = rule,
      minp_block = list(cosine = riposte_cosine)
    )
    fit$component_p[["block_cosine"]]
  }, numeric(1))
}

# The tolerance below allows for taking logs and exponentiating the reported
# p-values. We derive the ties by hand before computing any p-values.
test_that("one large cosine contribution ties three smaller contributions", {
  # Treat one person in each block of five. At ranks 1 through 5 the squared
  # scores are (3, 1, 0, 1, 3)/4. Dividing by their mean 2/5 gives the block
  # contributions (3, 1, 0, 1, 3) in units of 5/8.
  block <- factor(rep(1:3, each = 5))
  y <- seq_along(block) / 10
  draws <- expand.grid(a = 1:5, b = 1:5, c = 1:5)
  G <- rbind(diag(5)[, draws$a], diag(5)[, draws$b], diag(5)[, draws$c])
  observations <- with(draws, c(which(a == 1 & b == 3 & c == 3),
                                which(a == 2 & b == 2 & c == 2)))

  # At (1,3,3) and (2,2,2) we get 3+0+0 = 1+1+1. Below 3 we have one
  # way to get zero, 3*2 ways to get one and 3*2^2 ways to get two.
  # At 3 we have 3*2 ways to get one large term and 2^3 to get three small ones.
  inclusive <- 125 - (1 + 3 * 2 + 3 * 2^2)
  tied <- 3 * 2 + 2^3
  expect_equal(cosine_component_p(y, block, G, observations, "randomization"),
               rep(inclusive / 125, 2), tolerance = 1e-14)
  expect_equal(cosine_component_p(y, block, G, observations, "midp"),
               rep((inclusive - tied / 2) / 125, 2), tolerance = 1e-14)

  # Repeat the enumeration seven assignments at a time. The two observations
  # now lie in different batches. A draw function supplies only the redraws,
  # so start after the observation and leave six columns in the last batch.
  old <- options(riposte.batch_entries = 7L * nrow(G))
  on.exit(options(old))
  ordered <- observed_first(G, observations[1])
  used <- 1L
  draw <- function(k) {
    columns <- used + seq_len(k)
    used <<- used + k
    ordered[, columns, drop = FALSE]
  }
  des <- riposte_read_outcomes(list(y = y, z = ordered[, 1], block = block))
  fit <- riposte_test_exact(
    des, list(raw = function(y) { y }), draw, "minp", riposte_screen_control(),
    minp_pvalue = "randomization", minp_block = list(cosine = riposte_cosine),
    nresample = ncol(ordered) - 1L
  )
  expect_equal(fit$component_p[["block_cosine"]], inclusive / 125, tolerance = 1e-14)
})

test_that("unequal blocks with tied outcomes can give equal cosine totals", {
  # Treat one person per block. In the first block three outcomes tie.
  # The centered scores are proportional to (3,-1,-1,-1). Their squared
  # values divided by their mean square are 3, 1/3, 1/3, 1/3.
  block <- factor(rep(1:3, c(4, 3, 7)))
  y <- c(1, 2, 2, 2, 3:5, 6:12) / 10
  draws <- expand.grid(a = 1:4, b = 1:3, c = 1:7)
  G <- rbind(diag(4)[, draws$a], diag(3)[, draws$b], diag(7)[, draws$c])
  observations <- with(draws, c(which(a == 1 & b == 2 & c == 4),
                                which(a == 2 & b == 1 & c == 2)))

  # In blocks of three and seven the mean squares are 1/3 and 3/7.
  # At the two observations we get 3+0+0 = 1/3+3/2+7/6.
  # For a = 1 all 3*7 choices reach 3. Only b = 2 and c = 4 give equality.
  # Otherwise we need an endpoint in b (even 1/3 + 7/3 falls short).
  # Then c must contribute at least 7/6. Ranks 2 and 6 give exactly 7/6
  # because cos(pi/4)^2 = 1/2. Ranks 1 and 7 give more.
  inclusive <- 3 * 7 + 3 * 2 * 4
  tied <- 1 + 3 * 2 * 2
  expect_equal(cosine_component_p(y, block, G, observations, "randomization"),
               rep(inclusive / 84, 2), tolerance = 1e-14)
  expect_equal(cosine_component_p(y, block, G, observations, "midp"),
               rep((inclusive - tied / 2) / 84, 2), tolerance = 1e-14)
})

test_that("close but unequal cosine totals keep their order", {
  # Compare just two assignments. In the first block the two reflected
  # pairs sum to zero in column one. In column two, with x = pi/(n+1),
  # the sum is cos(x) + cos(8x) - cos(7x) - cos(4x)
  #          = 8 sin(5x/2) sin(x/2) sin(3x) sin(2x), strictly positive.
  # Each sine is smaller than its argument. After dividing the squared
  # sum by the variance 4*(n-4)/(2*n), the gap is below
  # 2*n*(60*x^4)^2/(4*(n-4)). For n = 300 this is below 2.57e-13.
  # For n = 900 it is below 4e-17. The pair adds 1 to both totals,
  # so rounding those totals to ordinary R numbers would hide the latter gap.
  for (n in c(300, 900)) {
    block <- factor(rep(1:2, c(n, 2)))
    y <- seq_along(block) / 10
    G <- matrix(0, nrow = n + 2, ncol = 2)
    G[c(1, 2, n - 1, n), 1] <- 1
    G[c(1, 8, n - 6, n - 3), 2] <- 1
    G[n + 1, ] <- 1

    # Only the larger total reaches itself. Both totals reach the smaller.
    # For mid-p each column gets half credit for itself.
    expect_equal(cosine_component_p(y, block, G, 1:2, "randomization"),
                 c(1, 1/2), tolerance = 1e-14, label = paste("Inclusive, n =", n))
    expect_equal(cosine_component_p(y, block, G, 1:2, "midp"),
                 c(3/4, 1/4), tolerance = 1e-14, label = paste("Mid-p, n =", n))
  }
})
