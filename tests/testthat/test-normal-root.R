## test-normal-root.R
##
## THE POINT. The large-sample min-p, riposte_minp_normal(), must give the
## same p-value on every machine for a given seed. It turns independent
## standard normal numbers into draws of the standardized statistics, which
## are N(0, C) with C their null correlation matrix. Any matrix A with
## A A' = C does that. Through 0.0.0.9016 riposte used A = V diag(sqrt(lambda))
## from eigen(C), and that A is not unique: eigen() may return any eigenvector
## with either sign, and any orthonormal basis of the eigenspace of a repeated
## eigenvalue. Two machines whose linear algebra libraries choose differently
## turn the same random numbers into different draws. On 2026-12-03 koelsch
## (Haswell OpenBLAS routines) and tripel (Sandybridge routines) gave, for the
## same seed, min-p p-values up to 0.00325 apart in block_test_power.
##
## The symmetric square root A = V diag(sqrt(lambda)) V' also satisfies
## A A' = C, and it is the only symmetric positive semidefinite matrix that
## does. A sign flip of a column v of V leaves v v' unchanged, and a change of
## basis inside an eigenspace leaves the projection onto that eigenspace
## unchanged, so this A is the same whatever eigen() returns.
##
## The tests use a real design, 6 blocks of 10 units with the rank block
## statistic, because its 12 by 12 correlation matrix (six representation
## sums and six per-block rank sums) already has both hard cases: the
## eigenvalue 1 twice, and an eigenvalue that is zero in exact arithmetic.
## They check:
##   1. the p-values of riposte_minp_normal() are the same when eigen()'s
##      result is replaced by one with flipped signs, and by one with another
##      basis of the repeated eigenspace;
##   2. the root is symmetric, its square is C, and it is unchanged under 50
##      random sign patterns and under the change of basis;
##   3. putting +1e-17 or -1e-17 in place of the zero eigenvalue leaves the
##      root unchanged;
##   4. the draws and the p-value for one seed equal numbers stored from
##      koelsch on 2026-12-03, so a machine that draws differently fails.

root_design <- function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(3)
  B <- 6L; nb <- 10L
  block <- factor(rep(seq_len(B), each = nb))
  z <- integer(B * nb)
  for (b in levels(block)) {
    ix <- which(block == b); z[ix][sample.int(nb, nb %/% 2L)] <- 1L
  }
  y <- rnorm(B * nb)
  scores <- riposte_score_matrix(y, block)$scores
  block_scores <- cbind(rank = within_block_rank(y, block))
  jc <- riposte:::riposte_joint_null_cov(scores, z, block, block_scores)
  sdv <- sqrt(diag(jc$Sigma))
  list(z = z, block = block, scores = scores, block_scores = block_scores,
       C = jc$Sigma / outer(sdv, sdv))
}

## The positions of two eigenvalues that are equal up to rounding.
repeated_pair <- function(values) {
  i <- which(abs(diff(values)) < 1e-10)[1]
  c(i, i + 1L)
}

## eigen(C) as another machine could return it: the same eigenvalues, with
## either some eigenvectors negated or the two eigenvectors of the repeated
## eigenvalue rotated by 30 degrees within the plane they span.
flip_signs <- function(e, signs) {
  e$vectors <- e$vectors %*% diag(signs, nrow = length(signs))
  e
}
rotate_pair <- function(e) {
  ij <- repeated_pair(e$values)
  th <- pi / 6
  e$vectors[, ij] <- e$vectors[, ij] %*% matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2, 2)
  e
}

test_that("the design's correlation matrix has a repeated eigenvalue and a zero eigenvalue", {
  ## If a later change to the scores removes either, the tests below no
  ## longer exercise the cases they are written for.
  ev <- eigen(root_design()$C, symmetric = TRUE)$values
  expect_false(is.na(repeated_pair(ev)[1]))
  expect_lt(abs(min(ev)), 1e-12)
})

test_that("the large-sample min-p gives the same p-values whatever eigen() returns", {
  d <- root_design()
  e <- eigen(d$C, symmetric = TRUE)
  real_root <- riposte:::riposte_normal_root
  run <- function(e_used) {
    ## evaluate the argument now: R would otherwise evaluate it inside the
    ## mock, after set.seed(11), and a sample() in it would shift the draws
    force(e_used)
    testthat::local_mocked_bindings(
      riposte_normal_root = function(C) real_root(C, e_used), .package = "riposte")
    set.seed(11)
    riposte:::riposte_minp_normal(d$scores, d$z, d$block, block_scores = d$block_scores,
                                  ndraws = 999L)
  }
  as_is <- run(e)
  set.seed(5)
  flipped <- run(flip_signs(e, sample(c(-1, 1), length(e$values), replace = TRUE)))
  rotated <- run(rotate_pair(e))
  expect_equal(flipped$p.value, as_is$p.value, tolerance = 1e-12)
  expect_equal(rotated$p.value, as_is$p.value, tolerance = 1e-12)
  expect_equal(flipped$component_p, as_is$component_p, tolerance = 1e-12)
  expect_equal(rotated$component_p, as_is$component_p, tolerance = 1e-12)
})

test_that("the root is symmetric, squares to C, and ignores eigen()'s signs and basis", {
  C <- root_design()$C
  e <- eigen(C, symmetric = TRUE)
  A <- riposte:::riposte_normal_root(C, e)
  expect_equal(A, t(A), tolerance = 1e-14)
  expect_equal(A %*% A, C, tolerance = 1e-10, ignore_attr = TRUE)
  set.seed(7)
  for (i in 1:50) {
    signs <- sample(c(-1, 1), length(e$values), replace = TRUE)
    expect_equal(riposte:::riposte_normal_root(C, flip_signs(e, signs)), A, tolerance = 1e-12)
  }
  expect_equal(riposte:::riposte_normal_root(C, rotate_pair(e)), A, tolerance = 1e-12)
})

test_that("an eigenvalue that is zero up to rounding contributes nothing to the root", {
  C <- root_design()$C
  e <- eigen(C, symmetric = TRUE)
  k <- which.min(abs(e$values))
  plus <- e; plus$values[k] <- 1e-17
  minus <- e; minus$values[k] <- -1e-17
  ## sqrt(1e-17) is about 3e-9, so a root that kept +1e-17 would differ from
  ## one that dropped -1e-17 by about 3e-9.
  expect_equal(riposte:::riposte_normal_root(C, plus),
               riposte:::riposte_normal_root(C, minus), tolerance = 1e-13)
})

test_that("the draws and the p-value for one seed are the numbers stored from koelsch", {
  d <- root_design()
  set.seed(11)
  draws <- matrix(rnorm(2L * ncol(d$C)), 2L, ncol(d$C)) %*% riposte:::riposte_normal_root(d$C)
  stored_draws <- matrix(c(
    -2.1252358132, -2.4126743958, 1.0350895268, 1.5662937389, 1.2910789630, -2.2032886340,
    -1.5248957846, -1.6053632878, -0.3845220537, -0.8843183803, -0.9199429455, -0.5907787331,
    -0.7373624502, -0.8457250522, -0.8972989034, -0.3129483561, -0.8604773835, -0.7337286082,
    -0.6668383734, -0.2923923771, 0.5067509516, -1.0541068871, -0.4652755312, -0.0997326232),
    nrow = 2L, byrow = TRUE)
  expect_equal(unname(draws), stored_draws, tolerance = 1e-8)
  set.seed(11)
  res <- riposte:::riposte_minp_normal(d$scores, d$z, d$block,
                                       block_scores = d$block_scores, ndraws = 999L)
  expect_equal(res$p.value, 0.655, tolerance = 1e-12)
})
