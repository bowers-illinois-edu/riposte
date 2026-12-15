## exact-test.R --- riposte_test() by re-randomization without covariance
## adjustment, with every comparison across assignments exact.
##
## THE POINT. The outcomes become exact fractions once, where riposte_test() and
## riposte_components() start. Every score, null covariance, and treated sum
## after that is exact, so two assignments that are equal in the recorded data
## count as tied and no others do (PLAN_exact_ties_2026-12-14.md).

## The design with its outcomes read as decimals: `y` as R stores the decimals,
## `yq` as exact fractions, and `reading`, the sentence the printed result shows.
riposte_read_outcomes <- function(des, decimals = NULL) {
  read <- riposte_exact_outcomes(des$y, decimals)
  des$y <- read$stored
  des$yq <- read$value
  des$reading <- read$reading
  des
}

## The exact scores of the representations that vary within some block, and
## their null covariance as R stores it, which the screen needs.
riposte_exact_parts <- function(des, representations) {
  scores <- riposte_exact_scores(des$yq, des$y, des$block, representations)
  constant <- riposte_exact_constant(scores)
  if (all(constant)) {
    stop("every representation is constant within blocks; nothing to test.", call. = FALSE)
  }
  kept <- names(representations)[!constant]
  scores <- scores[!constant]
  exact <- riposte_exact_cov(scores, des$block, des$z)
  Sigma <- matrix(as.numeric(exact), length(kept), length(kept), dimnames = list(kept, kept))
  riposte_assert_testable(Sigma)
  list(scores = scores, exact_Sigma = exact, Sigma = Sigma, kept = kept,
       dropped = names(representations)[constant])
}

riposte_test_exact <- function(des, representations, draws, statistic, screen,
                               alternative = "two.sided", minp_pvalue = "midp",
                               minp_quadratic = FALSE, minp_block = NULL,
                               nresample = 1999L) {
  ex <- riposte_exact_parts(des, representations)
  scr <- riposte_screen(ex$Sigma, screen)
  chosen <- statistic
  lambda <- 0
  if (statistic == "screen") {
    chosen <- if (scr$method == "threshold") { scr$choice } else { "quadratic" }
    if (scr$method == "shrink") { lambda <- scr$lambda }
  }
  common <- list(ex$scores, des$z, des$block, draws = draws, nresample = nresample)
  with_Sigma <- c(common, list(Sigma = ex$exact_Sigma))
  res <- switch(
    chosen,
    quadratic = do.call(riposte_quadratic, c(with_Sigma, list(lambda = lambda))),
    cauchy = do.call(riposte_cauchy, c(common, list(alternative = alternative))),
    max = do.call(riposte_max, c(with_Sigma, list(alternative = alternative))),
    minp = {
      block_scores <- if (!is.null(minp_block)) {
        riposte_minp_block_exact(des$yq, des$y, des$z, des$block, representations, minp_block)
      }
      do.call(riposte_minp, c(with_Sigma, list(alternative = alternative, pvalue = minp_pvalue,
                                           quadratic = minp_quadratic,
                                           block_scores = block_scores)))
    },
    hybrid = do.call(riposte_hybrid, with_Sigma)
  )
  out <- list(statistic = res$statistic, p.value = res$p.value, combination = chosen,
              condition = scr$condition, screen = if (statistic == "screen") { scr },
              df = res$df, kept = ex$kept, dropped = ex$dropped)
  ## the hybrid reports its seven observed mid-p values, the min-p the p-values
  ## it combined
  if (!is.null(res$component_p)) { out$component_p <- res$component_p }
  out
}
