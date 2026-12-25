# riposte

<!-- badges: start -->
[![R-CMD-check](https://github.com/bowers-illinois-edu/riposte/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bowers-illinois-edu/riposte/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/bowers-illinois-edu/riposte/graph/badge.svg)](https://app.codecov.io/gh/bowers-illinois-edu/riposte)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

Tests that combine several representations of an outcome to detect treatment
effects a difference of means misses, in completely randomized, block-randomized,
and cluster-randomized experiments. Users can choose direct re-randomization or,
for the unadjusted quadratic and Cauchy tests, an analytic approximation.

The name: Randomization Inference for Power via Outcome representationS, Tests,
and Estimation.

## Installation

riposte is not on CRAN. Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("bowers-illinois-edu/riposte")
```

For `engine = "enumerate"`, `sampler = "fastRI"` or
`engine = "saddlepoint"`, install fastRI 0.2.2 or later.
The default permutation test works without it.

```r
remotes::install_github("bowers-illinois-edu/fastRI@v0.2.2")
```

With `sampler = "fastRI"`, fastRI draws assignments in batches.
Riposte computes the scores and combines them. This option works
for unadjusted permutation tests with `statistic` set to `"minp"`,
`"max"`, `"quadratic"`, `"cauchy"`, `"hybrid"` or `"screen"`.
It excludes sensitivity analyses with `gamma`. Changing the sampler
can change the assignments for a given seed.

## Exact enumeration

Suppose we randomly choose one of three schools in each of two
districts, independently. We have one outcome per school here.

```r
library(riposte)
schools <- data.frame(y = c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3),
                      z = rep(c(0, 0, 1), 2), district = rep(1:2, each = 3))
riposte_test(y ~ z | district, schools, engine = "enumerate")
```

Riposte uses each of the 3 x 3 = 9 assignments once, including the
observed assignment. With pupil records, add `clusters = "school"`
to use one mean per school. Omit `nresample`, `sampler` and `seed`.

Start with the default batch size. If the assignment matrix exceeds
64 MiB, try `batch_size = 256L` or smaller. Riposte still stores sums
for all assignments. For more than 100,000 assignments or 50 million
treatment labels in total, use `engine = "permute"` to draw a sample.

## What it does

Given an outcome Y and a block- (or cluster-) randomized design, riposte builds
several within-block representations of Y --- raw values, ranks, mean pairwise
distance, mean rank distance, max distance, and a bounded transform --- and
tests the sharp null hypothesis that treatment changed no one's outcome.

By default `riposte_test()` runs the **min-p**, the test that Bowers and Burton
recommend. At the observed assignment and at every re-randomization it computes
seven p-values --- one for each of the six representations alone and one for
their quadratic combination --- and keeps the smallest. Its p-value is the share
of assignments whose smallest p-value is at most the observed one. The smallest
is chosen again at every re-randomization, so the test keeps its level however
the seven are computed. `riposte_minp_control()` sets how they are computed:
mid-p values (the default), ordinary randomization p-values, or the normal and
chi-square tails the paper's code uses. With randomization p-values the min-p
rejects at level alpha whenever one of the seven is at or below alpha / 7. A
one-sided test leaves the quadratic combination out, because the quadratic
combination responds to departures in both directions.

The other combinations remain available through `statistic`:

- a **quadratic** (energy/distance) omnibus that uses the full permutation
  covariance of the representations (`"quadratic"`);
- a **Cauchy** combination that uses only each representation's marginal
  calibration (`"cauchy"`);
- a **max** combination, the largest standardized representation (`"max"`);
- the **hybrid**, the Cauchy combination of the seven p-values above
  (`"hybrid"`); and
- a **screen** that chooses between the quadratic and the Cauchy from the
  conditioning of the permutation covariance (`"screen"`), a quantity fixed by
  the outcomes and the design, so choosing from it does not disturb the level.

By default, p-values use direct re-randomization under the specified design.
`engine = "asymptotic"` instead uses a chi-square reference for the quadratic
statistic. For the Cauchy combination, it computes individual chi-square p-values
and compares their mean Cauchy transform with a standard Cauchy distribution.
Both calculations are approximations; they do not have the permutation test's
finite-sample level guarantee.

The examples below use a simulated experiment: 20 blocks, each with six
clusters of two units, and three clusters treated in each block. Treatment
doubles the standard deviation of the outcome and leaves its mean unchanged,
an effect a difference of means cannot detect.

```r
library(riposte)
set.seed(20260929)
d <- data.frame(block   = factor(rep(1:20, each = 12)),
                cl      = factor(paste(rep(1:20, each = 12),
                                       rep(rep(1:6, each = 2), times = 20))),
                treated = rep(rep(0:1, each = 6), times = 20),
                x1      = rnorm(240))
d$outcome <- d$x1 + rnorm(240, sd = ifelse(d$treated == 1, 2, 1))

# Complete randomization: retain the total number treated.
riposte_test(outcome ~ treated, data = d,
             statistic = "quadratic", engine = "permute", seed = 1)
riposte_test(outcome ~ treated, data = d,
             statistic = "quadratic", engine = "asymptotic")

# Blocked randomization: retain each block's number treated.
riposte_test(outcome ~ treated | block, data = d,
             statistic = "cauchy", engine = "permute", seed = 1)
riposte_test(outcome ~ treated | block, data = d,
             statistic = "cauchy", engine = "asymptotic")
```

For an unadjusted minimum-p permutation test, you can use fastRI to
draw assignments. Riposte still computes all the statistics on each
assignment. Record the sampler and seed together because changing
samplers can change the draws even with the same seed.

```r
fit <- riposte_test(outcome ~ treated | block, data = d, seed = 1,
                    nresample = 10000, sampler = "fastRI")
fit
```

Omit `sampler` to reproduce draws from earlier versions of riposte.
With `sampler = "fastRI"`, the printed result identifies `cpp_smaller`.
Older versions of riposte silently ignored this argument. You can
verify the choice with `identical(fit$sampler, "fastRI")`.

To test with one representation alone, pass it as the only member of
`representations`. With the raw outcome, every choice of `statistic` gives the
same two-sided permutation test of the treated units' outcome sum, which has
the same p-value as the difference in means within blocks:

```r
riposte_test(outcome ~ treated | block, data = d,
             representations = list(raw = function(y) y), seed = 1)

# one-sided: are treated outcomes higher?
riposte_test(outcome ~ treated | block, data = d,
             representations = list(raw = function(y) y),
             statistic = "max", alternative = "greater", seed = 1)
```

On these data, where treatment changes the spread and not the mean, the raw
outcome alone gives p = 0.53 two-sided, while the blocked Cauchy combination
of all six representations above gives p = 0.004.

Both engines support both designs and both combinations shown above. The
asymptotic engine runs the min-p (the default), `"quadratic"`, `"cauchy"`,
`"hybrid"`, or `"max"`, without covariance adjustment. Its min-p refers the smallest p-value to
draws from the joint normal approximation, so it uses `nresample` and `seed`.
The screen needs the permutation engine.
`coin` is used for comparison tests, not required to run these
approximations. `riposte_components()` continues to report permutation mid-p
values, even when used alongside an asymptotic combined test.

## Status

Version 0.0.0.9012 makes the min-p the default; `NEWS.md` lists the changes in
each version.
Implemented: the outcome representations (open and user-supplied), the closed-form
Strasser-Weber moments (verified against `coin` and against full enumeration), the
min-p, quadratic, Cauchy, max, and hybrid combinations, the screen,
`riposte_test()` and `riposte_components()`, Rosenbaum's matched-pair tests,
controls-only covariance adjustment (refit per permutation), cluster-randomized
designs, and the combined Stephenson rank test.
Size and power directions are confirmed by simulation, exactness by enumeration,
and correctness by two rounds of adversarial multi-agent audit.

Open work: the adjusted quadratic/screen use Monte-Carlo moments (the closed-form
moments do not apply under per-draw residualization); `propertee` interoperation
and the few-cluster Neyman SE are not yet implemented. See `NEWS.md`.

```r
riposte_test(outcome ~ treated | block, data = d)                  # combined test (min-p default)
riposte_test(outcome ~ treated | block, data = d, adjust = ~ x1)   # covariance-adjusted
riposte_test(outcome ~ treated | block, data = d, clusters = "cl") # cluster-randomized
riposte_components(outcome ~ treated | block, data = d)            # per-representation diagnostics
```

See `vignette("riposte")` for a worked, policy-oriented introduction.

## Related packages

- **manytestsr** --- tree-structured testing that locates effects. riposte does
  not do tree testing.
- **CMRSS** --- the combined Stephenson rank test.
- **propertee** --- design-based estimation. riposte interoperates with it for
  covariance adjustment rather than duplicating it.

## License

MIT (c) Jake Bowers and Myla Burton.
