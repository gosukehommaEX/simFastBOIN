# Decision Table of the TITE-BOIN-ET and TITE-gBOIN-ET Designs

Tabulate the decision rules of the TITE-BOIN-ET design of Takeda, Morita
and Taguri (2020) and of its version for graded outcomes, TITE-gBOIN-ET
(Takeda et al., 2023): the effective sample sizes at which the decision
changes, for every number of DLTs and of responses, or every total
score, at the current dose. Such a table can be put into a protocol, so
that the decision can be looked up at any time during the trial.

## Usage

``` r
tite_boin_et_decision_table(
  target,
  target_resp,
  max_n,
  score = c(0, 1),
  score_resp = c(0, 1),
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

- max_n:

  Integer scalar. Largest number of patients that can be treated at a
  single dose.

- score, score_resp:

  Numeric vectors. Scores of the categories of the two outcomes, as in
  [`sim_tite_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md).
  The default `c(0, 1)` gives the table of the TITE-BOIN-ET design,
  whose totals are the numbers of DLTs and of responses.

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

An object of class `tite_boin_et_decision_table`, which is a data frame
with one row per outcome and total, and the columns

- outcome:

  `"toxicity"` or `"efficacy"`.

- total:

  Number of patients with the event observed so far, or the total of
  their scores.

- ess_low:

  Toxicity: it is low when the effective sample size is at least this
  value. Efficacy: it is not high when the effective sample size is at
  least this value. `NA` when `max_n` patients do not reach it.

- ess_high:

  Toxicity: it is high when the effective sample size is at most this
  value. Efficacy: it is high when the effective sample size is below
  this value. `Inf` when `max_n` patients cannot exceed it.

- n_excluded:

  Toxicity: the dose is excluded while it has at most this many
  patients. Efficacy: the dose is excluded once it has at least this
  many patients. `NA` when the total does not exclude it.

The attribute `"boundary"` holds the boundaries, an object of class
[`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md).

## Details

The effective sample size of an outcome is the number of patients at the
dose whose assessment of it is completed, those with the event included,
plus the follow-up times of the pending patients divided by the length
of the assessment window. It differs between the two outcomes, because
their windows do. The DLT rate of the design is the number of DLTs
divided by the effective sample size of the toxicity, so that the
comparison with `lambda1` and `lambda2` becomes one of the effective
sample size with a limit for each number of DLTs.

High toxicity leads to a de-escalation, high efficacy with a toxicity
that is not high to a stay, low toxicity with an efficacy that is not
high to an escalation; otherwise the design goes to the next higher dose
if it has not been tried, or else to the dose with the highest response
rate among the current dose and its neighbors. The exclusion rules count
every patient treated at the dose, a pending one as a patient without
the event.
[`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md)
and
[`tite_gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md)
give the dose of the next cohort from the data of all doses.

The rows end with the first total that leads to the same decision for
every number of patients up to `max_n`, because higher totals do so too.

## References

Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET:
Time-to-event Bayesian optimal interval design to accelerate
dose-finding based on both efficacy and toxicity outcomes.
Pharmaceutical Statistics, 19, 335-349.
[doi:10.1002/pst.1995](https://doi.org/10.1002/pst.1995)

Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
design to accelerate dose-finding accounting for ordinal graded efficacy
and toxicity outcomes. Biometrical Journal, 65(7), 2200265.
[doi:10.1002/bimj.202200265](https://doi.org/10.1002/bimj.202200265)

## See also

[`print.tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.tite_boin_et_decision_table.md),
[`plot.tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.tite_boin_et_decision_table.md),
[`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md),
[`tite_gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md),
[`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md),
[`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md)

## Examples

``` r
tite_boin_et_decision_table(target = 0.30, target_resp = 0.60, max_n = 12)
#> TITE-BOIN-ET decision table, up to 12 patients at a dose
#>   lambda1 = 0.14, lambda2 = 0.35, eta1 = 0.48
#> 
#> Toxicity
#>  DLTs Low toxicity High toxicity Excluded
#>     0       always             -        -
#>     1  ESS >= 7.15   ESS <= 2.85        -
#>     2            -   ESS <= 5.71   n <= 2
#>     3            -   ESS <= 8.57   n <= 4
#>     4            -  ESS <= 11.42   n <= 6
#>     5            -        always   n <= 9
#>     6            -        always  n <= 11
#>     7            -        always  n <= 12
#> 
#> Efficacy
#>  Responses High efficacy Excluded
#>          0             -  n >= 10
#>          1    ESS < 2.08        -
#>          2    ESS < 4.16        -
#>          3    ESS < 6.25        -
#>          4    ESS < 8.33        -
#>          5   ESS < 10.41        -
#>          6        always        -
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
#> ESS = patients with a completed assessment plus the follow-up of the pending
#> patients divided by the window; n = patients treated

# Graded outcomes: total scores in the place of the numbers of events
tab <- tite_boin_et_decision_table(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5, max_n = 9,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5)
)
head(tab)
#> TITE-gBOIN-ET decision table, up to 9 patients at a dose
#>   lambda1 = 0.1413, lambda2 = 0.3733, eta1 = 0.5
#> 
#> Toxicity
#>  Score Low toxicity High toxicity Excluded
#>    0.0       always             -        -
#>    0.5  ESS >= 2.36   ESS <= 0.89        -
#>    1.0  ESS >= 4.72   ESS <= 1.78        -
#>    1.5  ESS >= 7.08   ESS <= 2.67        -
#>    2.0            -   ESS <= 3.57        -
#>    2.5            -   ESS <= 4.46        -
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
#> ESS = patients with a completed assessment plus the follow-up of the pending
#> patients divided by the window; n = patients treated
```
