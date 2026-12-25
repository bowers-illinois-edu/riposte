## test.R --- the main user entry point.
##
## THE POINT. riposte_test() runs one combined test of the sharp null of no
## effect. The default p-value uses re-randomization. statistic = "minp" (the
## default since 0.0.0.9012, as the paper recommends) takes the smallest of the
## representations' p-values and the quadratic's; "screen" uses the closed-form
## Sigma to choose/blend the quadratic and the Cauchy; "quadratic", "cauchy",
## "max", and "hybrid" force a single combination. adjust /
## learner add controls-only covariance adjustment. Works for complete,
## block- and cluster-randomized designs (cluster: permutation over cluster
## assignments, effective n = number of clusters, CV folds at the cluster level).

#' Combined randomization-based test of the sharp null
#'
#' @param formula a design formula `Y ~ treatment` for complete randomization,
#'   or `Y ~ treatment | block` for randomization within blocks (or use `blocks`).
#' @param data a data.frame/data.table.
#' @param blocks optional block specification: a vector of labels or a column
#'   name in `data`. Omit when the block is in the formula as `| block`.
#'   With neither specification, the design fixes the total treated count.
#' @param clusters optional cluster specification for a cluster-randomized
#'   design: a vector of cluster labels or a column name in `data`. When given,
#'   the design is collapsed to one row per cluster (outcome and covariates
#'   aggregated by `cluster_agg`), treatment is permuted over clusters within
#'   blocks, and the effective sample size is the number of clusters. Treatment
#'   must be constant within a cluster and clusters must nest within blocks.
#' @param statistic which combination to use, spelled in full: `"minp"`
#'   (default), `"screen"`, `"quadratic"`, `"cauchy"`, `"max"`, `"hybrid"`, or
#'   `"adaptive"`. `"minp"` is single-step min-p, the test the paper recommends.
#'   At the observed assignment and at every re-randomization it computes each
#'   representation's p-value and, for a two-sided test, the quadratic
#'   combination's (seven p-values for the default six representations), and
#'   keeps the smallest. Its p-value is the share of assignments whose smallest
#'   p-value is at most the observed one. `minp` sets how the p-values are
#'   computed and whether the quadratic combination is one of them; see
#'   [riposte_minp_control()]. With the default mid-p values, several
#'   assignments can tie for the smallest minimum. With few random draws
#'   this can limit how small the combined p-value can be.
#'   The hybrid is the Cauchy combination of each representation's own
#'   p-value and the quadratic's p-value, all with equal weight. With a
#'   one-sided `alternative`, only `"minp"` (the default then, without the
#'   quadratic combination), `"max"`, and `"cauchy"` are available. Under
#'   `engine = "saddlepoint"` the default is `"screen"`, because that engine has
#'   no min-p.
#' @param alternative `"two.sided"` (default) counts evidence in either
#'   direction. `"greater"` counts only treated-score sums above their
#'   re-randomization mean, and `"less"` only sums below it. For scores that rise
#'   with the outcome --- the raw outcome, the rank, and both tails of
#'   [riposte_poly_reps()] --- `"less"` asks whether treated outcomes are lower,
#'   which is how to look for harm. The distance representations do not rise
#'   with the outcome, so a one-sided test of them asks instead whether treated
#'   units sit closer to (`"less"`) or farther from (`"greater"`) the rest of
#'   their block. Every alternative tests the same sharp null hypothesis of no
#'   effect; see Details.
#'   With `gamma`, or with `statistic = "adaptive"` (Rosenbaum's matched-pair
#'   tests), the test is one-sided: the default `"two.sided"` is read as `"greater"`,
#'   and an explicit `"two.sided"` is an error.
#' @param representations a named list of representation functions;
#'   [riposte_reps_default()] by default. Supply your own to combine a different
#'   set.
#' @param nresample number of re-randomizations for the Monte-Carlo combinations.
#'   With `engine = "asymptotic"` it is the number of draws from the joint
#'   normal approximation for the min-p, and other statistics ignore it.
#'   Omit this argument with `engine = "enumerate"`.
#'   For Monte Carlo tests riposte stores statistics for every draw.
#'   A batch holds at most `getOption("riposte.batch_entries")`
#'   entries of the units-by-assignments matrix (1e7 by default, about 80 MB);
#'   the batch size changes memory use and nothing else.
#' @param screen a [riposte_screen_control()] list, used when
#'   `statistic = "screen"`.
#' @param minp a [riposte_minp_control()] list, used when `statistic = "minp"`:
#'   how each p-value inside the min-p is computed (`pvalue`) and whether the
#'   quadratic combination is one of them (`quadratic`).
#' @param adjust optional covariance adjustment: either a one-sided covariate
#'   formula (e.g. `~ x1 + x2`) or a [riposte_adjust()] specification. When a bare
#'   formula, it is wrapped with `learner` (ridge by default). `NULL` means no
#'   adjustment. The combination is then computed on the controls-only residuals,
#'   refit inside each re-randomization; see [riposte_adjust()] for what is and is
#'   not exact under adjustment.
#' @param learner optional controls-only learner `(X, Y, control) -> Yhat` for
#'   covariance adjustment; [riposte_ridge_learner()] by default. Overrides the
#'   learner in an `adjust` specification if both are given.
#' @param adjust_refit refit the learner inside every re-randomization (`TRUE`,
#'   exact for any learner) or fit once and permute fixed residuals (`FALSE`, the
#'   shortcut). Used only when `adjust` is a bare formula.
#' @param cluster_agg how to aggregate the outcome (and covariates) within a
#'   cluster when `clusters` is given; the cluster mean by default.
#' @param seed optional integer seed (L'Ecuyer-CMRG) for reproducibility.
#'   With `engine = "asymptotic"` only the min-p uses random draws.
#'   With `engine = "enumerate"` leave `seed = NULL`.
#' @param engine With `"permute"` (default), riposte draws random assignments.
#'   With `"enumerate"`, riposte uses fastRI 0.2.2 or later to list all
#'   assignments. We assume that researchers choose the observed number of
#'   treated units or clusters uniformly at random within each block,
#'   independently across blocks. For complete randomization we use one block.
#'   Enumeration supports all six unadjusted combinations. Omit `adjust`,
#'   `gamma` and `statistic = "adaptive"` with this engine.
#'   `"asymptotic"` uses a chi-square reference for
#'   `statistic = "quadratic"`, with degrees of freedom equal to the numerical
#'   rank of the permutation covariance (the
#'   `"permute"` engine instead counts the representations that enter the
#'   quadratic). For `statistic = "cauchy"`, it computes
#'   each representation's two-sided p-value from its squared standardized
#'   statistic and a chi-square distribution on one degree of freedom, then
#'   combines them with the truncated Cauchy combination of Gui, Jiang, and Wang
#'   (2025); see `cauchy_truncation`. For `statistic = "hybrid"`, it adds the
#'   chi-square p-value of the quadratic to those p-values before combining.
#'   These are approximations, available without `adjust`, and do not require
#'   `coin` or `fastRI`. For `statistic = "max"`, it refers the largest
#'   standardized statistic (the largest absolute one for a two-sided test) to
#'   the joint normal distribution of the standardized statistics, with their
#'   null correlation matrix, as Rosenbaum (2012a) does; this needs the
#'   `mvtnorm` package. For `statistic = "minp"`, the default, it computes
#'   every p-value of the min-p from the normal and chi-square formulas and
#'   refers the smallest to `nresample` draws of the standardized statistics
#'   (and of the per-block sums of any block statistic) from their joint normal
#'   approximation, instead of to redrawn assignments; under the normal model
#'   each formula p-value is exactly uniform, so `minp`'s `pvalue` setting does
#'   not apply. The screen has no large-sample version.
#'   `"saddlepoint"` uses fastRI 0.2.2 or later without drawing assignments.
#'   For `"cauchy"`, fastRI counts ties exactly at the smallest and largest
#'   possible sums. It approximates interior tails. riposte uses the
#'   original scores to preserve ties. If the
#'   scores in a block have the same sign and the largest absolute score
#'   is at most twice the smallest, riposte subtracts the score closest
#'   to zero. This subtraction is exact. If treatment or a score is
#'   constant within a block, riposte passes zeros for that score in
#'   that block. If treatment varies in just one block with
#'   one treated unit or one control, each component p-value is exact
#'   for the supplied scores. The combined Cauchy p-value remains
#'   approximate. For `"quadratic"`, fastRI uses a Gaussian
#'   approximation at or below the null mean of `Q`. Above the mean it
#'   uses a multivariate saddlepoint approximation for a few
#'   representations. It can still use the Gaussian approximation just
#'   above the mean or when the saddlepoint calculation is unreliable.
#'   The `"screen"` uses the permutation covariance to
#'   choose a combination or regularize the quadratic. Only these three
#'   combinations are available, all without `adjust`. See the README
#'   for installation instructions.
#' @param cauchy_truncation the share \eqn{t} of the Cauchy distribution kept by
#'   the large-sample Cauchy combination and hybrid, in (0, 1\]; 0.9 by default.
#'   Each p-value \eqn{p} is converted to \eqn{\tan((0.5 - t p)\pi)} as in Gui,
#'   Jiang, and Wang (2025), so a p-value of 1 converts to \eqn{\tan(-0.4\pi) =
#'   -3.08} rather than minus infinity; see [riposte_truncated_cauchy()]. `1`
#'   gives Liu and Xie's untruncated combination. Ignored when `cauchy_cap` is
#'   given. Used only with
#'   `engine = "asymptotic"`: the re-randomization Cauchy and hybrid combine mid-p
#'   values, which are never exactly 1.
#' @param cauchy_cap optional cap for the large-sample Cauchy combination and
#'   hybrid, in (0.5, 1\]: every p-value above it enters as the cap, and the
#'   p-values are then combined by Liu and Xie's untruncated combination. This
#'   is the rule of Bowers and Burton's code, with `cauchy_cap = 0.999`, so it
#'   reproduces the paper's Cauchy and hybrid p-values; see
#'   [riposte_capped_cauchy()]. `NULL` (default) uses `cauchy_truncation`
#'   instead. Giving both `cauchy_cap` and a `cauchy_truncation` other than 1
#'   is an error. Used only with `engine = "asymptotic"`.
#' @param decimals the number of decimal places the outcomes were recorded with,
#'   or `NULL` (default). riposte adds outcomes as decimals, without rounding, so
#'   that two assignments whose treated sums are equal in the data count as tied.
#'   By default it reads each outcome as the decimal R prints at 15 significant
#'   digits. That recovers an outcome recorded with up to 15 digits. It does not
#'   recover a difference that R computed: `9.9 - 9.8` prints as
#'   `0.0999999999999996`. For outcomes such as post minus pre, give the number of
#'   decimal places, and riposte rounds each outcome to them. With `clusters` and
#'   the default `cluster_agg`, riposte reads the units' outcomes and averages
#'   them exactly. The printed result says how the outcomes were read. Not
#'   available with `gamma` or `statistic = "adaptive"`.
#' @param gamma optional sensitivity parameter (`>=1`) for Rosenbaum's (2012)
#'  matched-pair tests. Giving `gamma` switches to those tests: the design must
#'  be matched pairs (blocks of two, one treated), the test is one-sided, and
#'  `representations` defaults to [riposte_pair_reps()]. With `statistic = "max"`
#'  this is "testing one hypothesis twice" (Biometrika 2012): the maximum of the
#'  standardized pair statistics. With `engine = "permute"` its p-value comes from
#'  the distribution of the signs of the pair differences when each is positive
#'  with chance `gamma / (1 + gamma)`, by listing every sign pattern (at most 16
#'  pairs with nonzero difference and `nresample >= 2^pairs`) or by drawing
#'  `nresample` patterns. At `gamma = 1` this is the randomization test of the
#'  sharp null; for `gamma > 1` it is an upper bound on the p-value under hidden
#'  bias no larger than `gamma`. `engine = "asymptotic"` gives the multivariate
#'  normal approximation of Rosenbaum (2012a) instead.
#' @param alpha level for the adaptive test's critical values, used for its
#'  decision `adaptive$reject`. The reported p-value does not depend on `alpha`:
#'  see [riposte_adaptive_pvalue()].
#' @param sampler The default `"riposte"` preserves earlier seeded draws.
#'   With `engine = "permute"`, `adjust = NULL` and `gamma = NULL`, use
#'   `"fastRI"` for the `cpp_smaller` sampler in fastRI 0.2.2 or later.
#'   This option supports `"minp"`, `"max"`, `"quadratic"`, `"cauchy"`,
#'   `"hybrid"` and `"screen"`. Both samplers
#'   preserve the treated count in each block and draw whole clusters
#'   when you specify `clusters`. Record the sampler and seed together.
#'   The same seed can give different assignments across samplers.
#'   Omit `sampler` with `engine = "enumerate"`.
#' @param batch_size Optional positive whole number of assignments per batch
#'   for `engine = "enumerate"` only. By default riposte uses up to 1,024
#'   assignments per batch and targets at most one million treatment labels.
#'   For cluster randomization each cluster contributes one label per assignment.
#'   A smaller batch reduces memory for the assignment matrix. Riposte still
#'   stores sums for every assignment.
#' @param ... reserved.
#' @return an object with the observed statistic, the p-value, the
#'   combination used, the condition number, and (for `"screen"`) the choice made.
#'   With `engine = "enumerate"`, riposte returns `enumerated = TRUE`,
#'   the total `n_assignments` and `nresample = 0L`. The combined p-value
#'   uses every assignment once, including the observation and all ties.
#'   Even with normal or chi-square component p-values, riposte compares
#'   the observed minimum with the minima over all assignments.
#'   With `engine = "permute"`, the p-value is the share of the
#'   `nresample` re-randomizations at least as extreme as observed, with the
#'   observed assignment included. That observed-inclusion convention makes the
#'   test's level exactly valid in finite samples for any `nresample` (the p-value
#'   estimates, rather than equals, the full-enumeration value, so it varies with
#'   the seed). Without adjustment, riposte computes the moments and the
#'   screen's condition number from the design and outcomes. With adjustment,
#'   it pools the observed assignment and all draws for these calculations.
#'   With `engine = "asymptotic"`, the p-value uses
#'   the stated approximation, not a permutation count, and `nresample` is zero
#'   except for the min-p.
#'   Cauchy results from this engine also include `component_p`, the individual
#'   chi-square p-values, and hybrid results add the quadratic's. With
#'   `engine = "permute"` or `"enumerate"`, hybrid results include `component_p`, the seven
#'   observed mid-p values, and min-p results include `component_p`, the observed
#'   p-values it combined, and `minp`, the rule and whether the quadratic
#'   combination was included. When fastRI draws the assignments, the
#'   result includes `sampler = "fastRI"`.
#'
#' @details
#' Enumeration stops if the design exceeds 100,000 assignments or 50 million
#' treatment labels in total. For larger designs use `engine = "permute"`.
#' If only the assignment matrix exceeds 64 MiB, reduce `batch_size`.
#'
#' With `engine = "permute"` or `"enumerate"`, riposte considers the representations in
#' the order listed for the quadratic combination. It keeps a treated sum
#' if the sums already kept leave more than `2^-26` of its variance
#' unexplained. With nearly redundant scores, changing their order can
#' change the statistic, degrees of freedom and p-value.
#'
#' With adjustment, riposte centers the treated sums R stored after each
#' refit. It gives the observed assignment and every draw equal weight,
#' including repeated draws. It computes the departures from this pooled
#' mean and the quadratic as exact fractions. Rounding in the refits
#' remains. The normal and chi-square tail probabilities used with
#' `minp = riposte_minp_control(pvalue = "asymptotic")` still involve rounding.
#'
#' The chi-square approximation requires a normal limit for the standardized
#' treated-score sums on their nondegenerate subspace. A large number of units
#' alone does not ensure this when individual scores dominate their variance.
#' For the Cauchy combination, dependent component p-values do not in general
#' yield an exactly standard Cauchy statistic: the analytic upper tail is an
#' approximation, not a finite-sample level guarantee.
#'
#' A one-sided test is still a test of the sharp null of no effect, and it holds
#' its level under that null like the two-sided test. With `"less"`, the
#' default engine, no covariance adjustment, representations that depend on the
#' outcome only through its within-block ranks, and no tied outcomes, it also
#' holds its level under the weaker hypothesis that the treatment lowered no
#' unit's outcome, though it may have raised some (Caughey, Dafoe, Li, and
#' Miratrix 2023, "Randomisation inference beyond the sharp null", JRSS-B 85:
#' 1471-1491). The ranks in each block are the same numbers whatever the
#' treatment did, so the re-randomization distribution does not change, and
#' raising treated outcomes can only raise the observed treated-score sums, so
#' the p-value can only grow. The same holds for `"greater"` with "raised" and
#' "lowered" exchanged.
#'
#' The asymptotic Cauchy calculation works with the logarithms of the
#' p-values, so a p-value too small for its converted value to be stored still
#' gives a representable combined p-value. An exactly zero component statistic
#' gives an individual p-value of one. With the default `cauchy_truncation`,
#' that p-value converts to \eqn{\tan(-0.4\pi)}, a finite number, and the
#' other p-values still count. With `cauchy_truncation = 1` it converts to minus
#' infinity and the combined p-value is one unless an opposing infinite term
#' makes the sum undefined, which gives an error. This engine never switches
#' silently to permutations.
#'
#' With `gamma` or `statistic = "adaptive"`, `riposte_test()` runs the matched-pair
#' tests of Rosenbaum (2012a, 2012b) instead of the block tests above. At `gamma = 1`
#' they test the sharp null of no effect; for `gamma > 1` they bound the p-value under
#' a hidden bias that could change each pair's chance of treatment by the factor
#' `gamma`. They follow the `testtwice` package, which the tests check against,
#' and Tables 2 and 3 of the Biometrika paper, which they reproduce.
#' See [riposte_pair_reps()] for the statistics and [riposte_adaptive_test()] for the
#' adaptive test.
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(block = factor(rep(1:4, each = 10)),
#'                 treated = rep(rep(0:1, each = 5), times = 4))
#' d$outcome <- rnorm(40) + 0.8 * d$treated
#'
#' # the default: the min-p over the six default representations' p-values and
#' # the quadratic combination's
#' riposte_test(outcome ~ treated | block, data = d, nresample = 499, seed = 1)
#'
#' # Optional C++ draws and exact enumeration for a smaller experiment.
#' if (requireNamespace("fastRI", quietly = TRUE) &&
#'     packageVersion("fastRI") >= "0.2.2") {
#'   riposte_test(outcome ~ treated | block, data = d, nresample = 499,
#'                seed = 1, sampler = "fastRI")
#'   riposte_test(outcome ~ treated | block, data = d, nresample = 499,
#'                seed = 1, sampler = "fastRI", statistic = "max")
#'
#'   # Treat one of three people in each block. All 3 * 3 = 9 assignments
#'   # fit in one default batch. With batch_size = 4L we use 4, 4 and 1.
#'   small <- data.frame(y = c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3),
#'                       z = rep(c(0, 0, 1), 2), b = rep(1:2, each = 3))
#'   riposte_test(y ~ z | b, small, engine = "enumerate", batch_size = 4L)
#' }
#'
#' # the same min-p with randomization p-values inside, for which the min-p's
#' # p-value is at most 7 times the smallest of the seven
#' riposte_test(outcome ~ treated | block, data = d, nresample = 499, seed = 1,
#'              minp = riposte_minp_control(pvalue = "randomization"))
#'
#' # one representation, the raw outcome: every statistic then gives the same
#' # permutation test, with the p-value of the difference in means within blocks
#' raw <- list(raw = function(y) y)
#' riposte_test(outcome ~ treated | block, data = d, representations = raw,
#'              nresample = 499, seed = 1)
#'
#' # one-sided: are treated outcomes higher?
#' riposte_test(outcome ~ treated | block, data = d, representations = raw,
#'              statistic = "max", alternative = "greater", nresample = 499,
#'              seed = 1)
#'
#' # the screen, which chooses between the quadratic and the Cauchy combination
#' riposte_test(outcome ~ treated | block, data = d, statistic = "screen",
#'              nresample = 499, seed = 1)
#'
#' # matched pairs: Rosenbaum's (2012) tests. A pair is a block of two units with
#' # one treated. gamma = 1 tests the sharp null by random sign flips (one-sided)
#' set.seed(2)
#' pairs <- data.frame(pair = rep(1:30, each = 2), treated = rep(c(1,0), 30))
#' pairs$outcome <- rnorm(60) + 0.5 * pairs$treated
#' riposte_test(outcome ~ treated | pair, data = pairs, gamma = 1, nresample = 999, seed = 1)
#'
#' # the same pairs under hidden bias of size 1.5: an upper bound on the p-value,
#' # from random sign patterns that are each positive with chance 1.5 / 2.5
#' riposte_test(outcome ~ treated | pair, data = pairs, gamma = 1.5, nresample = 999, seed = 1)
#'
#' # the exact adaptive test (Brown and Noether)
#' riposte_test(outcome ~ treated | pair, data = pairs, statistic = "adaptive", gamma = 1.5)
#'
#' # the normal approximation to the bound (needs the mvtnorm package)
#' if (requireNamespace("mvtnorm", quietly = TRUE))
#'   riposte_test(outcome ~ treated | pair, data = pairs, gamma = 1.5, engine = "asymptotic")
#' @references Gui, L., Jiang, Y., and Wang, J. (2025). Aggregating dependent
#'   signals with heavy-tailed combination tests. *Biometrika*, 112(4),
#'   asaf038. \doi{10.1093/biomet/asaf038}
#'
#'   Rosenbaum, P.R. (2012a). Testing one hypothesis twice in observational studies.
#'   *Biometrika*, 99(4), 763-774. \doi{10.1093/biomet/ass032}
#'
#'   Rosenbaum, P.R. (2012b). An exact adaptive test with superior design sensitivity
#'   in an observational study of treatments for ovarian cancer. *Annals of Applied
#'   Statistics*, 6(1), 83-105. \doi{10.1214/11-AOAS508}
#' @export
riposte_test <- function(formula, data, blocks = NULL, clusters = NULL,
                        statistic = c("minp", "screen", "quadratic", "cauchy", "max",
                                      "hybrid", "adaptive"),
                        representations = riposte_reps_default(),
                        nresample = 1999L,
                        screen = riposte_screen_control(),
                        minp = riposte_minp_control(),
                        adjust = NULL, learner = NULL, adjust_refit = TRUE,
                        cluster_agg = mean, seed = NULL,
                        engine = c("permute", "saddlepoint", "asymptotic", "enumerate"),
                        alternative = c("two.sided", "greater", "less"),
                        cauchy_truncation = 0.9, cauchy_cap = NULL, decimals = NULL, ...,
                        gamma = NULL, alpha = 0.05, sampler = "riposte",
                        batch_size = NULL) {
  statistic_given <- !missing(statistic)
  alternative_given <- !missing(alternative)
  ## require the full name: "max" and "minp" share a first letter, so partial
  ## matching would make the meaning of an abbreviation depend on which
  ## combinations exist
  choices <- eval(formals(sys.function())$statistic)
  if (statistic_given && (length(statistic) != 1L || !statistic %in% choices))
    stop("statistic must be one of ", paste0("\"", choices, "\"", collapse = ", "),
         ", spelled in full.", call. = FALSE)
  statistic <- match.arg(statistic)
  engine <- match.arg(engine)
  alternative <- match.arg(alternative)
  if (engine == "enumerate") {
    riposte_check_enumeration(!missing(nresample), !missing(sampler), seed, adjust,
                              gamma, statistic)
  } else {
    if (!is.null(batch_size)) {
      stop('batch_size requires engine = "enumerate".', call. = FALSE)
    }
    riposte_check_sampler(sampler, engine, statistic, adjust, gamma)
  }
  # Rosenbaum (2012) matched-pair tests: a sensitivity analysis (`gamma`) or the
  # exact adaptive test. One-sided, matched pairs only; see riposte_pair_reps()
  if (!is.null(gamma) || statistic == "adaptive") {
    if (alternative == "two.sided") {
      if (alternative_given)
        stop("the matched-pair tests are one-sided; use alternative = \"greater\" ",
             "or \"less\".", call. = FALSE)
      alternative <- "greater"
    }
    if (!is.null(decimals))
      stop("`decimals` is not available for Rosenbaum's matched-pair tests ",
           "(`gamma` or statistic = \"adaptive\").", call. = FALSE)
    if (!statistic_given) statistic <- "max"
    if (missing(representations) && statistic != "adaptive")
      representations <- riposte_pair_reps()
    return(riposte_test_pair_design(formula, data, blocks, clusters, statistic,
                                    representations, nresample, adjust, seed,
                                    engine, gamma, alpha, alternative,
                                    match.call()))
  }
  riposte_check_truncation(cauchy_truncation)
  ## the paper's rule for a p-value near 1 (riposte_capped_cauchy()) replaces the
  ## truncation; the two are different rules, so asking for both is an error
  if (!is.null(cauchy_cap)) {
    riposte_check_cap(cauchy_cap)
    if (!missing(cauchy_truncation) && cauchy_truncation != 1)
      stop("give cauchy_cap or cauchy_truncation, not both: cauchy_cap applies the ",
           "paper's rule (p-values above the cap enter as the cap, then Liu and Xie's ",
           "combination) in place of the truncation of Gui, Jiang, and Wang.",
           call. = FALSE)
  }

  if (!inherits(minp, "riposte_minp_control"))
    stop("`minp` must come from riposte_minp_control().", call. = FALSE)

  ## No statistic named: the min-p, which the paper recommends, except under the
  ## saddlepoint engine, which has no min-p and keeps the screen.
  if (!statistic_given && engine == "saddlepoint") statistic <- "screen"

  ## The quadratic squares every departure from the null mean, and the screen and
  ## the hybrid use it, so none of the three has a one-sided form. A one-sided
  ## min-p leaves the quadratic out. Only Cauchy supports one-sided
  ## alternatives with the saddlepoint approximation.
  if (alternative != "two.sided") {
    one_sided_here <- if (engine == "saddlepoint") {
      "cauchy"
    } else {
      c("cauchy", "max", "minp")
    }
    if (!statistic %in% one_sided_here) {
      stop("with engine = \"", engine, "\", a one-sided test needs statistic = ",
           paste0("\"", one_sided_here, "\"", collapse = " or "), ".",
           if (engine == "saddlepoint") {
             ' The min-p and the max need engine = "permute", "enumerate" or "asymptotic".'
           },
           " The quadratic, the screen, and the hybrid have no one-sided form.",
           call. = FALSE)
    }
  }
  ## the min-p includes the quadratic combination for a two-sided test unless the
  ## user says otherwise, and cannot include it for a one-sided test
  minp_quadratic <- minp$quadratic %||% (alternative == "two.sided")
  if (statistic == "minp" && minp_quadratic && alternative != "two.sided")
    riposte_minp_one_sided_error(alternative)
  if (statistic == "minp" && !is.null(minp$block)) {
    if (alternative != "two.sided") riposte_minp_block_one_sided_error(alternative)
    if (!is.null(adjust))
      stop("The block statistic is not yet available with covariance adjustment. ",
           "Under adjustment the scores change at every re-randomization, so each ",
           "block's variance would have to come from the re-randomizations as well. ",
           "Leave out `block` in riposte_minp_control(), or drop `adjust`.", call. = FALSE)
    if (is.character(minp$block) && !all(minp$block %in% names(representations)))
      stop("`block` in riposte_minp_control() names ",
           paste0("\"", setdiff(minp$block, names(representations)), "\"", collapse = ", "),
           ", which is not among the representations (",
           paste(names(representations), collapse = ", "), "). Name a representation, ",
           "or give a named list of score functions.", call. = FALSE)
  }
  if (engine == "enumerate") {
    nresample <- 0L
  } else if (engine == "asymptotic") {
    if (!statistic %in% c("minp", "quadratic", "cauchy", "hybrid", "max"))
      stop("engine = \"asymptotic\" has no version of the screen. Use statistic = ",
           "\"minp\" (the default), \"quadratic\", \"cauchy\", \"hybrid\", or \"max\", ",
           "or engine = \"permute\".", call. = FALSE)
    if (!is.null(adjust))
      stop("engine = \"asymptotic\" does not support covariance adjustment; ",
           "use engine = \"permute\".", call. = FALSE)
    ## the large-sample min-p draws its reference from the normal approximation,
    ## nresample draws; every other large-sample statistic draws nothing
    if (statistic == "minp") {
      nresample <- riposte_check_nresample(nresample)
      if (!is.null(seed)) { RNGkind("L'Ecuyer-CMRG"); set.seed(seed) }
    } else nresample <- 0L
  } else {
    nresample <- riposte_check_nresample(nresample)
    if (!is.null(seed)) { RNGkind("L'Ecuyer-CMRG"); set.seed(seed) }
  }

  ## the saddlepoint engine refers the Cauchy, the quadratic, and the screen's
  ## choice between them to fastRI without re-randomizing; the max needs a joint
  ## saddlepoint not yet built, and adjustment is not available draws-free
  if (engine == "saddlepoint") {
    if (statistic == "hybrid")
      stop("engine = \"saddlepoint\" does not support statistic = \"hybrid\". Use ",
           "engine = \"permute\" or engine = \"asymptotic\".", call. = FALSE)
    if (statistic %in% c("max", "minp"))
      stop("engine = \"saddlepoint\" does not support statistic = \"", statistic,
           "\"; it needs a joint saddlepoint that is not yet implemented. Use ",
           "engine = \"permute\".", call. = FALSE)
    if (!is.null(adjust))
      stop("engine = \"saddlepoint\" does not support covariance adjustment; ",
           "use engine = \"permute\".", call. = FALSE)
  }

  des <- riposte_read_outcomes(riposte_parse_design(formula, data, blocks), decimals)
  reading <- des$reading

  ## build the (unit-level) covariate matrix once if adjusting, so it can be
  ## collapsed alongside the design under cluster randomization
  spec <- NULL; X <- NULL
  if (!is.null(adjust)) {
    spec <- if (inherits(adjust, "riposte_adjust")) adjust
            else riposte_adjust(adjust,
                                learner = learner %||% riposte_ridge_learner(),
                                refit = adjust_refit)
    if (!is.null(learner)) spec$learner <- learner
    X <- riposte_covariate_matrix(spec$covariates, data)
  }

  ## cluster randomization: collapse to one row per cluster (the sampling unit)
  n_units <- length(des$y); n_clusters <- NA_integer_
  if (!is.null(clusters)) {
    cl <- riposte_resolve_clusters(clusters, data, n_units)
    col <- riposte_collapse_clusters(des$y, des$z, des$block, cl, X, cluster_agg,
                                     yq = des$yq)
    des <- list(y = col$y, yq = col$yq, z = col$z, block = col$block)
    X <- col$X; n_clusters <- col$n_clusters
  }

  # Construct the generator after collapsing clusters. riposte_over_draws()
  # requests only the columns it needs and puts the observation first.
  draws <- if (sampler == "fastRI") {
    fastRI::blocked_randomization_batches(des$z, des$block, nresample,
                                         batch_size = nresample, sampler = "cpp_smaller")
  }

  out <- if (engine == "enumerate") {
    riposte_test_enumerated(des, representations, statistic, screen, alternative,
                            minp$pvalue, minp_quadratic, minp$block, batch_size)
  } else if (is.null(adjust)) {
    riposte_test_unadjusted(des, representations, draws, statistic, screen, engine,
                            alternative, cauchy_truncation, minp$pvalue, minp_quadratic,
                            minp$block, cauchy_cap, nresample)
  } else {
    riposte_test_adjusted(des, X, representations, draws, statistic, screen, spec,
                          alternative, minp$pvalue, minp_quadratic, nresample)
  }

  if (sampler == "fastRI") { out$sampler <- sampler }
  structure(c(out, list(
    requested = statistic,
    cauchy_cap = if (engine == "asymptotic" && statistic %in% c("cauchy", "hybrid"))
      cauchy_cap,
    minp = if (identical(out$combination, "minp"))
      list(pvalue = if (engine == "asymptotic") "asymptotic" else minp$pvalue,
           quadratic = minp_quadratic,
           block = riposte_minp_block_names(out$component_p)),
    alternative = alternative,
    engine = engine,
    n = length(des$y),
    n_units = n_units,
    n_clusters = n_clusters,
    nblocks = nlevels(des$block),
    nresample = nresample,
    adjusted = !is.null(adjust),
    clustered = !is.null(clusters),
    reading = reading,
    call = match.call()
  )), class = "riposte_test")
}

## unadjusted path: riposte_test_exact() (exact-test.R) for re-randomization, and
## the two approximate engines here
riposte_test_unadjusted <- function(des, representations, draws, statistic, screen,
                                    engine = "permute", alternative = "two.sided",
                                    truncation = 0.9, minp_pvalue = "midp",
                                    minp_quadratic = FALSE, minp_block = NULL,
                                    cauchy_cap = NULL, nresample = 1999L) {
  if (engine == "permute") {
    return(riposte_test_exact(des, representations, draws, statistic, screen, alternative,
                              minp_pvalue, minp_quadratic, minp_block, nresample))
  }
  # A shrinkage screen always uses the quadratic test.
  need_original <- engine == "saddlepoint" &&
    (statistic == "cauchy" || (statistic == "screen" && screen$method == "threshold"))
  sm <- riposte_prepare_scores(des$y, des$block, representations, need_original)
  if (ncol(sm$scores) == 0L)
    stop("every representation is constant within blocks; nothing to test.",
         call. = FALSE)

  if (engine == "asymptotic")
    return(riposte_test_asymptotic(des, sm, statistic, alternative, truncation,
                                   cauchy_cap, minp_quadratic,
                                   if (statistic == "minp" && !is.null(minp_block))
                                     riposte_minp_block_scores(des$y, des$z, des$block,
                                                               representations, minp_block),
                                   nresample))

  ## draws-free saddlepoint combinations. The Cauchy needs no joint covariance; the
  ## quadratic (and the screen's choice between it and the Cauchy) need the
  ## permutation Sigma, which also lets the screen regularize a rank-deficient metric
  ## (shrink) or fall back to the Cauchy (threshold) instead of inverting a singular M.
  if (engine == "saddlepoint") {
    chosen <- statistic
    scr <- NULL
    metric <- "cov"
    if (statistic %in% c("screen", "quadratic")) {
      moments <- riposte_sw_moments(sm$scores, des$z, des$block)
      riposte_assert_testable(moments$Sigma)
      scr <- riposte_screen(moments$Sigma, screen)
      if (statistic == "screen") {
        chosen <- if (scr$method == "threshold") scr$choice else "quadratic"
        if (scr$method == "shrink") metric <- scr$Sigma
      }
    }
    res <- if (chosen == "quadratic") {
      riposte_quadratic_spa(sm$scores, des$z, des$block, metric = metric)
    } else {
      riposte_cauchy_spa(sm$scores, des$z, des$block, alternative, original = sm$original)
    }
    return(list(
      statistic = res$statistic, p.value = res$p.value, combination = chosen,
      condition = if (is.null(scr)) NA_real_ else scr$condition,
      screen = if (statistic == "screen") scr else NULL,
      df = if (chosen == "quadratic") res$rank else NA_integer_,
      component_p = res$component_p,
      kept = sm$kept, dropped = sm$dropped))
  }

}

## adjusted path: refit-per-permutation residuals + Monte-Carlo moments. X is the
## (possibly cluster-collapsed) covariate matrix built by the caller.
riposte_test_adjusted <- function(des, X, representations, draws, statistic,
                                  screen, spec, alternative = "two.sided",
                                  minp_pvalue = "midp", minp_quadratic = FALSE,
                                  nresample = 1999L) {
  rp <- riposte_residual_perm_stats(des$y, X, des$block, draws, spec$learner,
                                    representations, spec$refit, z = des$z,
                                    nresample = nresample)
  comb <- riposte_adjusted_combination(rp$stats, statistic, screen, alternative,
                                       minp_pvalue, minp_quadratic)
  out <- list(statistic = comb$result$statistic, p.value = comb$result$p.value,
              combination = comb$chosen, condition = comb$condition,
              screen = comb$screen, df = comb$result$df, kept = rp$kept,
              dropped = setdiff(names(representations), rp$kept),
              refit = spec$refit)
  if (!is.null(comb$result$component_p)) out$component_p <- comb$result$component_p
  out
}
