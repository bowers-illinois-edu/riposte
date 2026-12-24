# Cosine of the within-block rank

Each unit gets \\\cos(\pi r / (n_b + 1))\\, where \\r\\ is the rank of
its outcome among the \\n_b\\ outcomes of its block. Tied outcomes
receive their average rank. In a block of 50 distinct outcomes, the
correlation between these scores and the ranks is about -0.99.

## Usage

``` r
riposte_cosine(y)
```

## Arguments

- y:

  numeric vector (a single block's outcomes).

## Value

A numeric vector of cosine scores in the order of `y`. R rounds these
scores, so comparing sums computed from this vector can split ties.

## Details

Bowers and Burton (Section 4.7) use this score to detect effects that
raise outcomes in some blocks and lower them in others. Within each
block, riposte centers the sum of the treated units' scores at its
randomization mean and divides by its randomization standard deviation.
It squares the result before adding across blocks, so opposite signs
cannot cancel. It omits blocks with zero variance.

The default min-p test omits cosine. To include it, pass
`block = list(cosine = riposte_cosine)` to
[`riposte_minp_control()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_minp_control.md).
In a two-sided permutation test without covariate adjustment,
[`riposte_test()`](https://bowers-illinois-edu.github.io/riposte/reference/riposte_test.md)
uses the ranks to compare the totals across assignments exactly. With
`clusters` and the default `cluster_agg = mean`, riposte ranks the exact
means of the recorded outcomes within each block.

For the cosine component, `pvalue = "randomization"` counts ties in full
and `pvalue = "midp"` (the default) counts half of each tie. With
`pvalue = "asymptotic"`, riposte uses a chi-square approximation. The
combined permutation p-value counts ties in the minimum in full under
all three rules.

## Examples

``` r
riposte_cosine(c(3.2, -1, 0.5, 7))
#> [1] -0.309017  0.809017  0.309017 -0.809017

# Treat one person in each block of three. The lowest and highest
# ranks give opposite scores, so either gives the same squared value.
d <- data.frame(y = c(3.1, 3.2, 3.3, 2.1, 2.2, 2.3),
                z = c(0, 0, 1, 0, 0, 1), site = rep(1:2, each = 3))
fit <- riposte_test(
  y ~ z | site, data = d, nresample = 199, seed = 17,
  minp = riposte_minp_control(pvalue = "randomization",
                             block = list(cosine = riposte_cosine))
)
# Two choices in each block give the maximum, so 2 * 2 = 4 of the
# 3 * 3 = 9 possible assignments tie. With 199 random draws plus the
# observation, the cosine p-value can differ from 4/9.
fit$component_p[["block_cosine"]]
#> [1] 0.415
fit$p.value  # Combined min-p test
#> [1] 0.335
```
