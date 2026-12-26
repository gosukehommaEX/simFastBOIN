# Decision Table of the gBOIN-ET Design

Tabulate the decision rule of the gBOIN-ET design of Takeda, Morita and
Taguri (2022): the total toxicity and efficacy scores of the patients at
the current dose at which the decision changes, for every number of
patients. Such a table can be put into a protocol, so that the decision
of every cohort can be looked up during the trial.

## Usage

``` r
gboin_et_decision_table(
  target,
  target_resp,
  score,
  score_resp,
  max_n,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  lambda1 = NULL,
  lambda2 = NULL,
  eta1 = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.99,
  p_eli = NULL,
  p_eli_resp = NULL,
  prior = rep(1/6, 6)
)
```

## Arguments

- target:

  Numeric scalar. Target value of the mean normalized toxicity score,
  for example `0.47 / 1.5` for a target equivalent toxicity score of
  0.47 with a largest score of 1.5.

- target_resp:

  Numeric scalar. Target value of the mean normalized efficacy score,
  for example `0.95 / 1.5` for a target equivalent efficacy score of
  0.95 with a largest score of 1.5.

- score:

  Numeric vector, one value per row of `p_grade`. Score of each toxicity
  category, for example `c(0, 0.5, 1, 1.5)` for grades 0 or 1, 2, 3
  and 4. The scores are divided by their maximum.

- score_resp:

  Numeric vector, one value per row of `p_resp_grade`. Score of each
  efficacy category, for example `c(0, 1, 1.5)` for stable or
  progressive disease, partial response and complete response. The
  scores are divided by their maximum.

- max_n:

  Integer scalar. Largest number of patients that can be treated at a
  single dose.

- p_saf:

  Numeric scalar. Highest DLT probability deemed subtherapeutic.
  Defaults to `0.1 * target`, the value recommended by Takeda et al.
  (2018), which is far below the `0.6 * target` of the BOIN design.

- p_tox:

  Numeric scalar. Lowest DLT probability deemed overly toxic. Defaults
  to `1.4 * target`.

- p_saf_resp:

  Numeric scalar. Highest response probability deemed subtherapeutic.
  Defaults to `0.6 * target_resp`.

- lambda1, lambda2, eta1:

  Numeric scalars or `NULL`. Boundaries of the mean toxicity score and
  of the mean efficacy score. Defaults to `NULL`, the boundaries of
  [`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md)
  for the targets. Give all three to use other values, such as those
  printed in an article.

- cutoff_eli:

  Numeric scalar. A dose is no longer admissible when the posterior
  probability that its DLT rate is below `p_eli` falls below
  `1 - cutoff_eli`. Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A dose is no longer admissible when the posterior
  probability that its response rate is above `p_eli_resp` falls below
  `1 - cutoff_eli_resp`. Defaults to 0.99.

- p_eli:

  Numeric scalar or `NULL`. DLT probability of the rule above. Defaults
  to `NULL`, which uses `target` as the 'boinet' package does. Takeda et
  al. (2018) used 0.40 with a cutoff of 0.90.

- p_eli_resp:

  Numeric scalar or `NULL`. Response probability of the rule above.
  Defaults to `NULL`, which uses `p_saf_resp` as the 'boinet' package
  does. Takeda et al. (2018) used 0.20 with a cutoff of 0.90.

- prior:

  Numeric vector of length 6. Prior probabilities of the six hypotheses.
  Defaults to `rep(1 / 6, 6)`, the noninformative choice of the article.
  The third hypothesis, under which every decision is correct, does not
  enter the criterion.

## Value

An object of class `gboin_et_decision_table`, which is a data frame with
one row per number of patients and the columns

- n:

  Number of patients at the dose, 1 to `max_n`.

- tox_low:

  The toxicity is low when the total toxicity score is at most this
  value.

- tox_high:

  The toxicity is high when the total toxicity score is at least this
  value.

- tox_excluded:

  The dose is excluded for its toxicity when the total toxicity score is
  at least this value; `NA` when no total excludes it.

- resp_high:

  The efficacy is high when the total efficacy score is at least this
  value.

- resp_excluded:

  The dose is excluded for its efficacy when the total efficacy score is
  at most this value; `NA` when no total excludes it.

The attribute `"boundary"` holds the boundaries, an object of class
[`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md),
and the attribute `"limits"` a matrix with the limits of the total
scores before they are moved to a total that the scores can give.

## Details

The totals are those of the scores as given, not normalized. The
decision follows from the two totals:

- high toxicity: de-escalate;

- toxicity not high and high efficacy: stay;

- low toxicity and efficacy not high: escalate;

- otherwise: go to the next higher dose if it has not been tried, or
  else to the dose with the highest mean efficacy score among the
  current dose and its neighbors.

Which dose is given then also depends on the doses excluded, see
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md);
[`gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md)
gives the dose of the next cohort from the data of all doses.

With the scores `c(0, 1)` for both outcomes the totals are the numbers
of DLTs and of responses, and the table agrees with
[`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md).
Like that one, the table holds for `boinet_compatible = FALSE`.

## References

Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
Bayesian optimal interval design for optimal dose-finding accounting for
ordinal graded efficacy and toxicity in early clinical trials.
Biometrical Journal, 64(7), 1178-1191.
[doi:10.1002/bimj.202100263](https://doi.org/10.1002/bimj.202100263)

## See also

[`print.gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.gboin_et_decision_table.md),
[`plot.gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.gboin_et_decision_table.md),
[`gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md),
[`sim_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md),
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)

## Examples

``` r
# Toxicity grades 0 or 1, 2, 3 and 4, and stable or progressive disease,
# partial response and complete response
tab <- gboin_et_decision_table(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 12
)
print(tab, cohort_size = 3)
#> gBOIN-ET decision table
#>   toxicity scores : 0.0, 0.5, 1.0, 1.5
#>   efficacy scores : 0.0, 1.0, 1.5
#>   lambda1 = 0.1413, lambda2 = 0.3733, eta1 = 0.5 (normalized mean scores)
#> 
#> Number of patients treated at the current dose (columns):
#>                                   3   6   9   12
#> Low toxicity if total score <=  0.5 1.0 1.5  2.5
#> High toxicity if total score >= 2.0 3.5 5.5  7.0
#> Excluded for toxicity if >=     3.5 6.0 8.0 10.0
#> High efficacy if total score >= 2.5 5.0 7.0  9.5
#> Excluded for efficacy if <=      NA  NA 0.0  1.0
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
```
