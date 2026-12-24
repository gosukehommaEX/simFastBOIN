# Decision Boundaries of the gBOIN Design

Tabulate the boundaries of the gBOIN design of Mu et al. (2019) for
toxicity grades that carry scores: the total toxicity scores of the
patients at a dose that lead to escalation, de-escalation and
elimination, for every number of patients. They are the rules of
[`gboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_simulate.md),
written for the totals that the scores of the trial can give.

## Usage

``` r
gboin_boundary(
  target,
  score,
  max_n,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  extrasafe = FALSE,
  offset = 0.05,
  elim_rule = c("posterior", "count")
)
```

## Arguments

- target:

  Numeric scalar. Target value of the mean normalized toxicity score, as
  in
  [`gboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_simulate.md):
  the target of the mean score divided by the largest score.

- score:

  Numeric vector. Score of each toxicity category, for example
  `c(0, 0.5, 1, 1.5)` for grades 0 or 1, 2, 3 and 4.

- max_n:

  Integer scalar. Largest number of patients that can be treated at a
  single dose.

- p_saf:

  Numeric scalar. Highest mean normalized score deemed subtherapeutic.
  Defaults to `0.6 * target`.

- p_tox:

  Numeric scalar. Lowest mean normalized score deemed overly toxic.
  Defaults to `1.4 * target`.

- cutoff_eli:

  Numeric scalar. Posterior probability cutoff for dose elimination.
  Defaults to 0.95.

- extrasafe:

  Logical scalar. When `TRUE`, also tabulate the safety stopping
  boundary applied at the lowest dose. Defaults to `FALSE`.

- offset:

  Numeric scalar between 0 and 0.5. Amount by which `cutoff_eli` is
  relaxed for the safety stopping rule. Defaults to 0.05.

- elim_rule:

  Character scalar, either `"posterior"` (the default) or `"count"`. How
  a dose is eliminated, see
  [`gboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_simulate.md).

## Value

An object of class `gboin_boundary`, which is a list with components

- n:

  Number of patients, 1 to `max_n`.

- b_esc:

  Escalate when the total score is at most this value; `NA` when no
  total score escalates.

- b_deesc:

  De-escalate when the total score is at least this value.

- b_elim:

  Eliminate the dose when the total score is at least this value; `NA`
  when no total score eliminates it.

- b_stop:

  Safety stopping boundary at the lowest dose, all `NA` unless
  `extrasafe` is `TRUE`.

- limits:

  Matrix with one row per number of patients and the columns `"esc"`,
  `"deesc"` and `"elim"`: the limits themselves, on the scale of the
  total score, before they are moved to a total that the scores can
  give.

- lambda_e, lambda_d:

  The boundaries of the mean normalized score.

together with the design parameters used.

## Details

With `x` the total of the scores of the `n` patients at a dose divided
by the largest score, the design escalates when `x / n <= lambda_e`,
de-escalates when `x / n >= lambda_d` and eliminates the dose, from
three patients on, when the posterior probability that its mean
normalized score exceeds `target` is above `cutoff_eli`. An eliminated
dose is always left for the dose below.

The boundaries are given for the total of the scores as they are, not
normalized. Only some totals can occur, multiples of 0.5 for the scores
`c(0, 0.5, 1, 1.5)`, and `b_esc` is the largest of them that escalates,
`b_deesc`, `b_elim` and `b_stop` the smallest that de-escalate,
eliminate the dose and stop the trial. With the scores `c(0, 1)` the
total is the number of DLTs, and the boundaries are those of
[`boin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md)
as long as the de-escalation boundary is below the elimination boundary.

## References

Mu, R., Yuan, Y., Xu, J., Mandrekar, S. J. and Yin, J. (2019). gBOIN: a
unified model-assisted phase I trial design accounting for toxicity
grades, and binary or continuous end points. Journal of the Royal
Statistical Society: Series C, 68, 289-308.
[doi:10.1111/rssc.12263](https://doi.org/10.1111/rssc.12263)

## See also

[`print.gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.gboin_boundary.md),
[`plot.gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.gboin_boundary.md),
[`gboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_simulate.md),
[`boin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md)

## Examples

``` r
# Equivalent toxicity scores with a target of 0.47 and a largest score of 1.5
gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5), max_n = 12)
#> gBOIN decision boundaries
#>   scores                       : 0.0, 0.5, 1.0, 1.5
#>   target mean score            : 0.47 (normalized 0.3133)
#>   lambda_e / lambda_d          : 0.2471 / 0.3746 (normalized)
#>   cutoff_eli                   : 0.95
#> 
#> Number of patients treated at the current dose (columns):
#>                                 1   2   3   4   5   6   7   8   9  10  11   12
#> Escalate if total score <=    0.0 0.5 1.0 1.0 1.5 2.0 2.5 2.5 3.0 3.5 4.0  4.0
#> De-escalate if total score >= 1.0 1.5 2.0 2.5 3.0 3.5 4.0 4.5 5.5 6.0 6.5  7.0
#> Eliminate if total score >=    NA  NA 3.5 4.5 5.0 6.0 6.5 7.5 8.0 8.5 9.0 10.0

# With the scores 0 and 1 the boundaries are those of the BOIN design
gboin_boundary(target = 0.30, score = c(0, 1), max_n = 9)$b_esc
#> [1] 0 0 0 0 1 1 1 1 2
boin_boundary(target = 0.30, max_n = 9)$b_esc
#> [1] 0 0 0 0 1 1 1 1 2
```
