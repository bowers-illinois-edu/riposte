# Changelog

## riposte (development version)

- With `engine = "enumerate"`,
  [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  now uses fastRI 0.2.2 or later to evaluate all assignments for
  unadjusted combined tests. For cluster randomization it enumerates
  assignments of whole clusters. Use `batch_size` to limit the number of
  assignments held at once. The default remains `engine = "permute"`.

- Permutation min-p tests with the optional `riposte_cosine` block
  statistic can now run faster with randomization or mid-p component
  p-values. When rounding could change the order of the cosine totals or
  hide a tie, riposte recomputes the affected totals at high precision.
  The default min-p test omits cosine.

- When you add `riposte_cosine` as a block statistic to a permutation
  min-p test, riposte now preserves ties in the total across blocks.
  Rounding the cosine scores could split a tie and change both the
  cosine p-value and the combined p-value.

- With covariate adjustment, riposte now centers the treated sums
  exactly as stored after each refit. Rounding the pooled mean could
  split ties or make different departures equal. This could change the
  p-value for min-p, Cauchy, hybrid or max.

- With or without adjustment, a score named `deparse.level` now
  contributes a column of p-values to min-p, Cauchy and hybrid tests.
  The max test now reports small nonzero statistics even when R rounds
  their squares to zero. This reporting change leaves the p-value
  unchanged.

- With covariate adjustment, riposte now compares quadratic statistics
  using exact fractions of the treated sums R stored after each refit.
  Rounding the covariance could separate ties and change the quadratic
  p-value or the combined min-p when only the draw order changed. The
  hybrid and screen use the same correction.

- Adjusted permutation tests now use the same rule for nearly redundant
  scores as unadjusted tests. In the order listed, riposte keeps a score
  if the previously kept scores leave more than `2^-26` of its variance
  unexplained. With nearly redundant scores, the order of the scores can
  affect the quadratic statistic, its degrees of freedom and p-value.

- `engine = "saddlepoint"` and `sampler = "fastRI"` now require fastRI
  0.2.2 or later. This minimum includes the corrections to linear
  saddlepoint p-values introduced in fastRI 0.1.1 and 0.1.2. The default
  permutation test still works without fastRI.

- For Cauchy tests with `engine = "saddlepoint"`, riposte now uses the
  original scores. Subtracting block means first could change ties and
  p-values when rows changed order. We use zeros where treatment or a
  score is constant within a block. We also subtract a common offset
  when scores have the same sign and are within a factor of two of each
  other. The subtraction is exact. These changes also apply when the
  screen selects Cauchy.

- riposte now finds a block’s median from the values before R rounds
  them. For the Huber representation, riposte divides by the block’s
  median absolute deviation. In 0.0.0.9018 riposte sorted the absolute
  deviations as R stores them, rounded to about 16 digits. R could store
  two different deviations, such as 10^18 - 2 and 10^18 - 1, as the same
  number. riposte could then take either one as the median absolute
  deviation, depending on the order of the rows. That happened only when
  outcomes in one block differed by a factor of about 10^16 or more,
  such as 1, 2 and 10^18. For such outcomes the Huber scores can differ
  from those of 0.0.0.9018. The p-value of any permutation test that
  uses the Huber scores can differ too.

- In
  [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md),
  `sampler = "fastRI"` now selects the C++ sampler `cpp_smaller` for six
  unadjusted permutation tests. These are the minimum-p, maximum,
  quadratic, Cauchy, hybrid and screen. The default sampler and its
  seeded draws are unchanged.

- For `engine = "saddlepoint"`, riposte now calls `fastRI` (formerly
  `fastperm`). At the smallest and largest possible treated sums, fastRI
  counts every assignment tied at the extreme. This can change Cauchy
  p-values. The default permutation test still works without either
  package.

## riposte 0.0.0.9018

- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  and
  [`riposte_components()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_components.md)
  now compare re-randomizations without rounding and without a tie
  tolerance. R rounds when it adds, so two assignments whose treated
  sums are equal in the data could have different sums in R. Through
  0.0.0.9017 riposte therefore counted two statistics as equal when they
  were within about 1.5e-8 of each other. With outcomes recorded in
  small units, such as 0.000001, that rule also counted different sums
  as equal, so the p-value depended on the units of the outcome. riposte
  now reads each outcome as the decimal R prints at 15 significant
  digits. From those decimals it computes the six default
  representations, the treated sums, the quadratic, the max, the min-p,
  and the block statistic as exact fractions, with the `gmp` package.
  P-values can differ from those of 0.0.0.9017. Rosenbaum’s matched-pair
  tests (`gamma`, `statistic = "adaptive"`) are unchanged.

- The new argument `decimals` gives the number of decimal places the
  outcomes were recorded with. Use it when you subtracted one
  measurement from another in R. For example, R prints 9.9 - 9.8 as
  0.0999999999999996 at 15 digits. With `decimals = 1`, riposte reads
  that outcome as 0.1. The printed result says how riposte read the
  outcomes.

- The Cauchy combination and the hybrid average tangents of mid-p
  values, so riposte cannot compute them as fractions. Two different
  sets of mid-p values can have the same average. When two averages
  agree to 11 digits in R, riposte computes both again with 80 decimal
  places and counts them as equal if they agree to 50 digits.

- The quadratic combination takes the representations in the order
  listed. For each one, riposte regresses its treated sum on the treated
  sums already taken, using their null covariance. It leaves the
  representation out when 1 - R^2 is 2^-26 (about 1.5e-8) or less.
  Before, riposte dropped small eigenvalues of the correlation matrix.
  `df` is now the number of representations the quadratic uses.

- The polynomial rank scores of
  [`riposte_poly_reps()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_poly_reps.md)
  with a whole `zeta` are now computed as fractions. Under covariance
  adjustment riposte now adds the rank sums of the residuals without
  rounding.

- Two units in one block with the same outcome and the same covariates
  are interchangeable. With covariance adjustment, riposte now gives the
  same statistics to two assignments that differ only in which of those
  units is treated.

- The matched-pair representations of
  [`riposte_pair_reps()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_pair_reps.md)
  now give equal ranks to pairs whose recorded outcomes differ by equal
  amounts.

- Tests take longer than before. With 1,999 re-randomizations and 200
  blocks of 20 units, the default test took 8.6 seconds on one laptop
  and 1.1 seconds before. The Huber representation takes most of the
  added time.

## riposte 0.0.0.9017

- `riposte_test(engine = "asymptotic")` with the min-p now gives the
  same p-value for a given `seed` on machines with different linear
  algebra libraries. The min-p draws the standardized statistics by
  multiplying independent normal numbers by a square root of their
  correlation matrix. Through 0.0.0.9016 that square root was built from
  [`eigen()`](https://rdrr.io/r/base/eigen.html) in a way that changed
  with the sign [`eigen()`](https://rdrr.io/r/base/eigen.html) gave each
  eigenvector, and libraries differ in the signs they return: two Linux
  servers gave p-values up to 0.00325 apart for one seed. riposte now
  uses the symmetric square root, which is the same whatever
  [`eigen()`](https://rdrr.io/r/base/eigen.html) returns. For a given
  seed, the p-value differs from the one 0.0.0.9016 gave by Monte Carlo
  error, as it would under another seed. The eight component p-values
  are unchanged.

## riposte 0.0.0.9016

- `riposte_test(engine = "asymptotic")` now runs the min-p, so the
  default statistic works with the large-sample engine. Every p-value of
  the min-p comes from the normal or chi-square formula, and the
  observed smallest is referred to `nresample` draws of the standardized
  statistics from their joint normal approximation instead of to redrawn
  assignments. The quadratic combination is a function of the same
  standardized statistics, and a block statistic is a sum of squared
  per-block standardized sums, which are jointly normal with them, so
  every p-value of the min-p is computed from each draw. The work per
  draw does not grow with the number of units. With the six single
  p-values only it is the large-sample max-T, up to the Monte Carlo
  error of the draws. `seed` makes it reproducible.

## riposte 0.0.0.9015

- riposte now draws re-randomizations a batch at a time and keeps only
  each assignment’s statistics, so memory no longer grows with
  `nresample`. Before, it held every redrawn assignment at once: about
  32 GB at 100,000 units and 40,000 re-randomizations. The option
  `riposte.batch_entries` sets the largest batch in matrix entries
  (default 1e7, about 80 MB). The batches are the same assignments in
  the same order as before, so every p-value for a given seed is
  unchanged.

## riposte 0.0.0.9014

- `riposte_test(cauchy_cap = 0.999)` applies the paper’s rule to the
  large-sample Cauchy combination and hybrid: every p-value above the
  cap enters as the cap, and Liu and Xie’s combination follows. A reader
  can then reproduce the paper’s Cauchy and hybrid p-values. The default
  is still the truncation of Gui, Jiang, and Wang at 0.9. On the paper’s
  example of seven p-values the cap gives 0.0030 and the truncation
  0.0021.
  [`riposte_capped_cauchy()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_capped_cauchy.md)
  computes the capped combination of any p-values.
- `riposte_test(statistic = "max", engine = "asymptotic")` refers the
  largest standardized statistic to the joint normal distribution of the
  standardized statistics, as Rosenbaum (2012) does and as the paper’s
  footnote in Section 4.4 says the software does. It works in every
  design, two-sided or one-sided, and needs the mvtnorm package. Before,
  only the matched-pair tests had it.
- With covariance adjustment, the Cauchy combination and the hybrid now
  measure each treated sum’s departure from its average over the
  observed and redrawn assignments, as the min-p, the max, and the
  quadratic combination do. Their adjusted p-values change slightly.
  Without adjustment nothing changes.

## riposte 0.0.0.9013

- `riposte_minp_control(block = )` adds a block statistic to the min-p
  for each score it names, one more p-value each. The block statistic
  standardizes the score’s treated sum within each block, squares it,
  and adds the squares over the blocks, so a treatment that raises
  outcomes in some blocks and lowers them in others does not cancel, as
  it can in every statistic that adds the blocks’ comparisons first.
  `block` takes the names of representations (for example
  `block = "rank"`) or a named list of score functions. Its p-value
  follows the min-p’s `pvalue` rule, and under `"asymptotic"` it is the
  chi-square tail on the number of blocks in the sum, as in the paper’s
  code. The default adds no block statistic. riposte leaves it out, with
  a message, when the design has one block or only blocks of two units,
  where it cannot add anything. It has no one-sided form and is not yet
  available with covariance adjustment; both requests stop with an error
  that says why.
- [`riposte_cosine()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_cosine.md)
  is the paper’s cosine score, the cosine of pi times the within-block
  rank divided by the block size plus one.
  `riposte_minp_control(block = list(cosine = riposte_cosine))` gives
  the paper’s min-p over eight p-values for a block-randomized
  experiment.

## riposte 0.0.0.9012

- The min-p is now
  [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)’s
  default statistic, as the paper (Bowers and Burton) recommends. For a
  two-sided test it takes the smallest of seven p-values at the observed
  assignment and at every re-randomization: each of the six default
  representations alone and the quadratic combination of the six. Its
  p-value is the share of assignments whose smallest p-value is at most
  the observed one. Before this version the default was the screen,
  which `statistic = "screen"` still gives. A one-sided test without a
  named statistic is now the min-p over the six one-sided p-values.
  Before, it was the max. Under `engine = "saddlepoint"`, which has no
  min-p, the default is still the screen.
- [`riposte_minp_control()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_minp_control.md),
  passed as `minp =`, sets how each p-value inside the min-p is computed
  and whether the quadratic combination is one of them.
  `pvalue = "midp"` (the default) uses mid-p values, as before.
  `pvalue = "randomization"` uses ordinary randomization p-values, for
  which the min-p’s p-value is at most K times the smallest of its K
  p-values, so the min-p rejects at level alpha whenever one of them is
  at or below alpha / K. With mid-p values that bound can fail, and the
  min-p’s p-value is at most 2K times the smallest mid-p value instead.
  `pvalue = "asymptotic"` uses the normal and chi-square tails, as the
  paper’s code does. The level is exact under all three, because the
  smallest p-value is chosen again at every re-randomization.
  `quadratic = NULL` (the default) includes the quadratic combination
  for a two-sided test and leaves it out for a one-sided test.
  `quadratic = TRUE` with a one-sided alternative is an error, because
  the quadratic combination responds to departures in both directions.
- With covariance adjustment, every p-value inside the min-p now
  measures each treated sum’s departure from its average over the
  observed and redrawn assignments, as the max and the quadratic
  combination already did. Before, the min-p measured departures from
  zero, so its adjusted results change slightly.
- Covariance-adjusted min-p results now include `component_p`.
- The website build leaves out `POINT.md`, `CLAUDE.md`, and
  `MINP_PLAN.md`, working notes that earlier builds published as pages.

## riposte 0.0.0.9011

- [`riposte_adaptive_smallest_level()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_adaptive_smallest_level.md)
  returns Rosenbaum’s own p-value for the exact adaptive test: the
  smallest level at which the test rejects, with its cutoffs chosen by
  conditions (4) to (6) of the paper (Annals of Applied Statistics
  6:83-105, p. 100). Rosenbaum chooses the cutoffs separately at each
  level, so this number can fall at or below a level more often than
  that level allows.
  [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  keeps
  [`riposte_adaptive_pvalue()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_adaptive_pvalue.md)
  as its p-value, returns Rosenbaum’s as `adaptive$rosenbaum_p`, and
  prints both.
- The reference page of the package website lists the matched-pair
  functions.

## riposte 0.0.0.9010

- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  runs the matched-pair tests of Rosenbaum (2012), “Testing one
  hypothesis twice” (Biometrika 99:763-774) and “An exact adaptive test
  with superior design sensitivity” (Annals of Applied Statistics
  6:83-105). A matched pair is a block of two units with one treated.
  Giving `gamma` (the sensitivity parameter, at least 1) or
  `statistic = "adaptive"` switches to these tests. They are one-sided:
  `alternative = "two.sided"`, the default, is read as `"greater"`, and
  asking for it explicitly is an error. They need matched pairs and do
  not support `clusters`, `adjust`, or `engine = "saddlepoint"`.
- With `gamma` the statistic is `"max"` by default: the largest of the
  standardized pair statistics (Wilcoxon, Brown, Noether, and the
  U-statistics (8, 7, 8) and (8, 6, 7), from
  [`riposte_pair_reps()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_pair_reps.md)).
  With the default engine its p-value comes from the distribution of the
  signs of the pair differences when each sign is positive with chance
  `gamma / (1 + gamma)`: every sign pattern is listed when there are 16
  or fewer nonzero pairs and `nresample` is at least 2^pairs, and
  otherwise `nresample` patterns are drawn. At `gamma = 1` this is the
  randomization test of the sharp null hypothesis. For `gamma > 1` it is
  an upper bound on the p-value under hidden bias no larger than
  `gamma`.
  [`riposte_pairs_perm_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_pairs_perm_test.md)
  takes the new `gamma` argument. `engine = "asymptotic"` gives the
  multivariate normal approximation of the paper, computed with
  `mvtnorm` (Suggests). The printed result calls it approximate.
  Statistics that are exact copies of each other, as happens with few
  pairs, count once in that probability.
- `statistic = "adaptive"` is the exact adaptive test: it rejects at
  level `alpha` when Noether’s B1 or Brown’s T = 2 B1 + B2 reaches its
  critical value, with the two values chosen by conditions (4) to (6) of
  the paper. Rosenbaum applies those conditions separately at each
  level, so the smallest level at which the test rejects is not a valid
  p-value. The reported p-value is the chance, under the sensitivity
  bound, of counts whose smallest rejecting level is at most the
  observed one (see
  [`riposte_adaptive_pvalue()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_adaptive_pvalue.md)).
  The decision at `alpha` and this p-value can disagree, so the printed
  result shows both.
- Brown’s and Noether’s scores and the adaptive test’s bands share one
  rule: a pair is in the top third when its rank is at least 2I/3 of the
  I pairs (as in `testtwice`), and in the middle third when its rank is
  at least I/3. Before, the adaptive test left out the rank exactly at
  2I/3 when I was a multiple of 3.
- The pair statistics are Strasser-Weber linear statistics: the
  better-off unit of each pair gets the score and the other gets zero.
  So
  [`riposte_components()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_components.md),
  the closed-form moments and the other combinations work on them. They
  need the ranks of the absolute differences across all pairs, so a
  representation of class `riposte_pooled_rep` takes `(y, block)` rather
  than one block’s outcomes.
- New tests reproduce the 12 single-statistic analyses of Table 2 and
  the combined analyses of Table 3 of the Biometrika paper to the
  printed three decimals, and the critical values of the Annals paper’s
  worked examples. They check the sign-pattern p-value and its bound
  against enumeration of all sign patterns, that the bound falls at or
  below a level with chance at most that level under several patterns of
  hidden bias, the adaptive test’s size and p-value against enumeration,
  and the normal approximation against the `testtwice` package
  (Suggests).

## riposte 0.0.0.9009

- `riposte_test(statistic = "minp")` computes single-step min-p: at
  every re-randomization it takes each representation’s mid-p value, the
  value the Cauchy and hybrid combinations use, and keeps the smallest.
  Its p-value is the share of re-randomizations whose smallest value is
  at most the observed one, exact in finite samples for any `nresample`.
  It gives the same p-value as the max when every representation’s
  statistic has the same null distribution, and a different one when a
  representation takes few values. It accepts a one-sided `alternative`
  and covariance adjustment, reports each representation’s observed
  mid-p value as `component_p`, and needs `engine = "permute"`. Because
  each representation’s most extreme re-randomization ties for the
  smallest mid-p value, its p-value cannot fall below about the number
  of representations divided by `nresample + 1`.
- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  requires the full name of the statistic and stops with an error on an
  abbreviation such as `"m"` or `"quad"`. Before `"minp"` was added,
  `"m"` matched `"max"` by partial matching.

## riposte 0.0.0.9008

- The large-sample Cauchy combination (`engine = "asymptotic"`) now uses
  the truncated conversion of Gui, Jiang, and Wang (2025, Biometrika
  112(4), asaf038): each p-value p becomes tan((0.5 - 0.9 p) pi), and
  with n p-values whose converted values sum to S the combined p-value
  is min(1, n P(Cauchy \> S) / 0.9). Liu and Xie’s conversion
  tan((0.5 - p) pi) sends p = 1 to minus infinity, so one representation
  whose treated sum equalled its mean set the combined p-value to 1; on
  Wallsten and Nteta’s 36-respondent comparison in the Sarkar and
  Coppock reanalysis it gave 1 where the difference in means gave 0.028,
  and it now gives 0.057. The new argument `cauchy_truncation` (default
  0.9) sets the share kept; `1` restores the old behaviour. The new
  exported function
  [`riposte_truncated_cauchy()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_truncated_cauchy.md)
  combines any vector of p-values this way.
- `riposte_test(statistic = "hybrid")` computes the Hybrid: the Cauchy
  combination of each representation’s own p-value and the quadratic’s,
  with equal weight. With the default engine it refers that statistic to
  the re-randomization distribution, using mid-p values as the Cauchy
  combination does; with `engine = "asymptotic"` it uses the truncated
  conversion. It has no saddlepoint version and no one-sided form.

## riposte 0.0.0.9007

- The two-sided asymptotic Cauchy test computes the chi-square lower
  tail below x = 1e-30 from sqrt(2x/pi) instead of
  [`pchisq()`](https://rdrr.io/r/stats/Chisquare.html), which Myla
  Burton reported gives platform-dependent results there. The two agree
  to double precision wherever
  [`pchisq()`](https://rdrr.io/r/stats/Chisquare.html) is accurate, so
  results on such platforms are unchanged.

- The quadratic combination no longer depends on the units of the
  outcome (issue
  [\#1](https://github.com/bowers-illinois-edu/riposte/issues/1)). It
  inverted the covariance of the score sums with
  [`MASS::ginv()`](https://rdrr.io/pkg/MASS/man/ginv.html), whose cutoff
  of sqrt(eps) times the largest eigenvalue dropped real directions when
  the rank sum’s variance was ~10^7 times the raw sum’s, as on survey
  scales; rescaling Y could then change Q and its p-value. It now
  divides each score sum by its standard deviation and inverts the
  correlation matrix (`riposte_std_pinv()`), which gives the same Q in
  exact arithmetic, and it reports as `df` the number of directions that
  inverse keeps (it reported [`qr()`](https://rdrr.io/r/base/qr.html)’s
  rank, which could exceed them). The asymptotic quadratic uses the same
  inverse. On an outcome with K \<= 7 values the quadratic now equals
  Pearson’s chi-square for the 2 x K table times (n - 1)/n on K - 1 df.
  Results change wherever `ginv()` had dropped a direction and are
  unchanged elsewhere.

- [`riposte_score_matrix()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_score_matrix.md)
  drops a representation as constant within blocks when its centred
  scores are within rounding error of zero relative to the size of its
  uncentred scores, instead of below the absolute number 1e-12, which
  dropped the raw score when Y was recorded in very small units.

- Two other fixed cutoffs of 1e-12 on a variance are gone for the same
  reason. Covariance adjustment drops a representation only when its
  statistics are constant relative to their own size, so it no longer
  drops the raw, distance, and max distance sums when Y is in small
  units. The check that refuses a design with no block holding both arms
  now looks for variances that are exactly zero, which is what such a
  design produces.

## riposte 0.0.0.9006

- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  and
  [`riposte_components()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_components.md)
  take `alternative = "greater"` or `"less"` for a one-sided test of the
  sharp null of no effect. A one-sided test counts only treated-score
  sums above (or below) their re-randomization mean. It is available for
  the max combination, which becomes the default when `alternative` is
  one-sided, and for the Cauchy combination; the quadratic and the
  screen have no one-sided form. The permutation, asymptotic (Cauchy,
  from one-sided normal tails), and saddlepoint (Cauchy, from
  `fastperm`’s one-sided saddlepoint) engines and covariance adjustment
  all support it.
  [`riposte_midp()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_midp.md)
  takes the same argument.

- [`riposte_poly_scores()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_poly_scores.md)
  and
  [`riposte_poly_reps()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_poly_reps.md)
  take `tail = "lower"`, scores that weight the bottom of each block for
  a treatment that lowers the outcomes of a few units. The lower-tail
  score of the unit at rank k of n_b is
  `-((n_b + 1 - k) / (n_b + 1))^(zeta - 1)`; the minus sign makes it
  rise with the outcome, so `alternative = "less"` means lower treated
  outcomes for the raw outcome, the rank, and both tails.

- With rank-based representations, the default engine, no covariance
  adjustment, and no tied outcomes, the one-sided test is also valid for
  the hypothesis that the treatment lowered no unit’s outcome (Caughey,
  Dafoe, Li, and Miratrix 2023). A new test checks the inequality behind
  this on a full enumeration, and another checks that the one-sided max
  computes the same statistic as
  [`CMRSS::pval_comb_block()`](https://bowers-illinois-edu.github.io/CMRSS/reference/pval_comb_block.html).

- Permutation p-values and mid-p values now count statistics within a
  relative tolerance of about 1.5e-8 as tied. Rank scores make many
  re-randomizations tie exactly, and floating-point summation separated
  such ties in their last bits, so whether a tied re-randomization
  counted as at least as extreme depended on rounding. Two exactness
  tests had matched that rounding: their designs (blocks of 4 with 2
  treated, one block of 4 clusters with 2 treated) give the same
  quadratic form at every assignment, so the exact p-value is 1. Those
  tests now use larger designs.

- A new vignette,
  [`vignette("harm")`](https://bowers-illinois-edu.github.io/riposte/articles/harm.md),
  looks for a few people harmed by a program, compares the one-sided
  test with the difference in means in a simulation, and uses `CMRSS`
  (now in Suggests) to ask how many were harmed and by how much. \#
  riposte 0.0.0.9005

- Polynomial rank scores as representations:
  `riposte_poly_scores(y, zeta)` gives the unit at within-block rank k
  of n_b the score `(k / (n_b + 1))^(zeta - 1)`, the score of Kim, Su,
  Bowers, and Li, and `riposte_poly_reps(zeta)` returns one
  representation per value of `zeta`. The default,
  `zeta = c(2, 7, 12, 17, 22)`, is the set in Bowers and Burton’s
  rank-score tables. Unlike the Stephenson score, the polynomial score
  stays in \[0, 1) in every block, and `zeta` need not be a whole
  number.

- The main vignette has a section on polynomial rank scores: how to
  supply your own `zeta`, how the largest `zeta` relates to the number
  of units per block whose gains the test should detect, and how to
  space the values so neighbouring scores are not near-copies of each
  other.

- The main vignette’s statement about the default p-value now says what
  the exactness means: if the program changed no one’s outcome, the
  chance of a p-value at or below 0.05 is at most 0.05, however many
  units or blocks there are.

- The covariance-adjustment paragraph of the main vignette no longer
  claims, without evidence in the package, that adjusting for covariates
  unrelated to the outcome loses almost no power. It now reports a
  simulation: with two covariates of pure noise and treatment raising
  the standard deviation from 1 to 1.35, the unadjusted test rejected in
  85 of 100 experiments and the adjusted test in 83. That simulation is
  a new test in `tests/testthat/test-power.R`.

## riposte 0.0.0.9004

- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  accepts `engine = "asymptotic"` for unadjusted quadratic and Cauchy
  tests. The quadratic uses a chi-square distribution with degrees of
  freedom equal to the numerical rank used in its covariance inverse.
  The Cauchy combination uses the individual chi-square p-values and a
  standard Cauchy upper tail. These are approximations, not
  finite-sample exact tests. The permutation engine remains the default;
  no new runtime dependency is required.
- A formula without a block, `Y ~ treatment`, specifies complete
  randomization with the observed total treated count fixed.
  `Y ~ treatment | block` and the `blocks` argument continue to specify
  randomization within blocks.
- Asymptotic mode uses no random draws, ignores `seed` and `nresample`,
  and labels printed p-values as approximate. Both chi-square tails are
  calculated directly on the log scale for the Cauchy combination to
  avoid losing very small probabilities. An exactly zero component
  statistic gives a p-value of one and a negative infinite Cauchy term;
  it is not replaced by a permutation mid-p value. This differs from the
  paper simulation library’s boundary fallback.
- The
  [`riposte_acat_term()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_acat_term.md)
  examples and main vignette show the paper’s Hybrid test: a Cauchy
  combination of the six individual p-values and the quadratic p-value,
  all at equal weight, using the existing functions.
- The asymptotic option requires an explicit `statistic = "quadratic"`
  or `"cauchy"`. Max, screen, and covariance-adjusted approximations are
  not implemented. Per-representation diagnostics from
  [`riposte_components()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_components.md)
  continue to use permutation mid-p values.

## riposte 0.0.0.9003

- The sixth default representation is now Huber’s psi,
  [`riposte_huber()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_huber.md):
  the departure from the block median in units of the block’s MAD,
  capped at +/- 1.345, dividing by the mean absolute departure when the
  MAD is zero. This matches the set of six in Bowers and Burton, “A More
  Powerful Test for Randomized Experiments” (working paper), and
  reproduces that paper’s computation. The element of
  [`riposte_reps_default()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_reps_default.md)
  is named `huber`;
  [`riposte_tanh()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_tanh.md)
  stays exported but is no longer in the default set. Results from
  [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  and
  [`riposte_components()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_components.md)
  with the default representations change accordingly.
- [`riposte_reps_proposal()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_reps_proposal.md)
  now swaps raw `tanh(y)` in for Huber’s psi, so it still returns six
  representations.

## riposte 0.0.0.9001

- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  gains an optional `engine` argument. The default `engine = "permute"`
  is unchanged (exact, brute-force re-randomization).
  `engine = "saddlepoint"` computes the unadjusted Cauchy combination
  with no re-randomization: each representation’s two-sided permutation
  p-value comes from a saddlepoint approximation to the exact
  within-block permutation distribution (via the optional `fastperm`
  package), and the Liu-Xie analytic tail combines them. It is an
  approximation, supports only `statistic = "cauchy"` without `adjust`
  (the quadratic and max need a multivariate saddlepoint not yet built),
  and is reached through
  [`requireNamespace("fastperm")`](https://bowers-illinois-edu.github.io/fastperm/),
  so it adds no formal dependency.

## riposte 0.0.0.9000

First working version. Block- and cluster-randomized combined
randomization tests, covariance adjustment, and the screen, all tested
and `R CMD check`-clean.

### Methods

- Outcome representations as an open, user-supplied set
  ([`riposte_reps_default()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_reps_default.md),
  [`riposte_reps_proposal()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_reps_proposal.md),
  the individual
  [`riposte_mean_dist()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_mean_dist.md),
  [`riposte_mean_rank_dist()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_mean_rank_dist.md),
  [`riposte_max_dist()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_max_dist.md),
  [`riposte_rank()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_rank.md),
  [`riposte_tanh()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_tanh.md)).
  The mean L1 distance is computed by a numerically stable centred
  closed form that matches the definitional sum-of-distances at any
  location offset (the manytestsr C++ prefix-sum form adds cancellation
  error there).
- Closed-form Strasser-Weber permutation moments
  ([`riposte_sw_moments()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_sw_moments.md)),
  verified against `coin` and against full enumeration.
- Three combinations on the representation linear statistics, all
  referred to the randomization distribution: the quadratic (full
  permutation covariance), the Cauchy (marginal mid-p, no clamp, no
  probit), and the max.
- The quadratic-vs-Cauchy screen
  ([`riposte_screen()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_screen.md)),
  shrinking the covariance toward its diagonal by a conditioning-driven
  intensity; its condition number is exactly ancillary to the
  assignment.
- [`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
  and
  [`riposte_components()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_components.md)
  — the user-facing test and the per-representation diagnostic. Default
  statistic is the screen.
- Covariance adjustment
  ([`riposte_adjust()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_adjust.md),
  [`riposte_ridge_learner()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_ridge_learner.md),
  [`riposte_lm_learner()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_lm_learner.md)):
  controls-only learner, residualize, refit inside every
  re-randomization (exact for any learner). The fit-once shortcut is
  available and documented as inexact under overfitting.
- Cluster-randomized designs (`clusters =`): collapse to the cluster
  level, permute clusters within blocks, effective n is the number of
  clusters.
- Combined Stephenson rank test as representations
  ([`riposte_stephenson_reps()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_stephenson_reps.md),
  [`riposte_stephenson_scores()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_stephenson_scores.md)).

### Validation

- Size held under the sharp null for every combination (quadratic 0.050,
  Cauchy 0.053, max 0.060) and for the screen and the cluster test.
- Power directions confirmed: the quadratic detects a cancelling effect
  and a scale change a difference in means misses; the Cauchy does not
  detect the cancelling effect; combined Stephenson beats a single
  Wilcoxon on a sparse upper-tail effect; ignoring clustering is
  anti-conservative.
- Exactness checked by full enumeration of tiny permutation
  distributions.
- Two rounds of adversarial multi-agent audit (correctness + the new
  cluster/Stephenson code), each finding verified by running R; all
  confirmed findings fixed.
- Policy-evaluator vignette (a Broader-Impacts deliverable).

### Exactness of the adjusted combinations

- The covariance-adjusted quadratic, max, and screen are exactly
  level-valid under the sharp null, for any learner and any `nresample`,
  when the metric is estimated from the POOLED set of statistics
  (observed + draws). Earlier code estimated it from the draws alone,
  which was anti-conservative (size ~0.12 at small `nresample`); the
  one-line fix pools. Proof and simulation evidence in
  `dev/theory-adjusted-exactness.md`; verified by simulation and by full
  enumeration. This resolves the two open theory items from the first
  handoff.

### Known limitations / open work

- The screen’s shrinkage rule is a sensible placeholder, not the settled
  Project 1 result; it is a power question only (exact level holds for
  any shrinkage rule).
- Cluster variance / few-cluster SE for ATE (Neyman) estimation is
  deferred to `propertee`; the Fisher (sharp-null) cluster test here is
  exact regardless.
- `propertee` interoperation is not yet implemented.
