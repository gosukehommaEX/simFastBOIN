# Next Dose in a gBOIN-ET Trial

Decide the dose of the next cohort of a trial run with the generalized
BOIN-ET (gBOIN-ET) design of Takeda, Morita and Taguri (2022), for
toxicity and efficacy outcomes with several categories, from the numbers
of patients in every category at every dose. The rules are those of
[`sim_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
gboin_et_next(
  target,
  target_resp,
  n_grade,
  n_resp_grade,
  current,
  score,
  score_resp,
  n_earlystop = NULL,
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
  boinet_compatible = FALSE,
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

- n_grade:

  Integer matrix. Number of patients in each toxicity category (rows, in
  the order of `score`) at each dose (columns, in increasing order).
  Doses not tried have zeros.

- n_resp_grade:

  Integer matrix with one column per dose. The same for the efficacy
  categories, in the order of `score_resp`. The totals of its columns
  must be those of `n_grade`.

- current:

  Integer scalar. Dose level of the last cohort.

- score:

  Numeric vector. Score of each toxicity category, for example
  `c(0, 0.5, 1, 1.5)` for grades 0 or 1, 2, 3 and 4, the first one for
  the patients without a toxicity event. The scores are divided by their
  maximum.

- score_resp:

  Numeric vector. Score of each efficacy category, for example
  `c(0, 1, 1.5)` for stable or progressive disease, partial response and
  complete response, the first one for the patients without an efficacy
  event. The scores are divided by their maximum.

- n_earlystop:

  Integer scalar or `NULL`. The trial stops once this many patients have
  been treated at any dose. Defaults to `NULL`, the maximum sample size,
  which is the default of the 'boinet' package.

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

- boinet_compatible:

  Logical scalar. Apply the rules of the 'boinet' package (version
  1.6.0) exactly. Defaults to `FALSE`, which keeps to Takeda et al.
  (2018), who do not allow dose skipping during escalation; see Details.

- prior:

  Numeric vector of length 6. Prior probabilities of the six hypotheses.
  Defaults to `rep(1 / 6, 6)`, the noninformative choice of the article.
  The third hypothesis, under which every decision is correct, does not
  enter the criterion.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. `doses` holds the totals of the scores as
given, `tox_score` and `resp_score`, and the mean normalized scores,
`tox_mean` and `resp_mean`.

## Details

When the mean toxicity score lies between `lambda1` and `lambda2` and
the mean efficacy score is at most `eta1`, the design goes to the dose
with the highest mean efficacy score among the current dose and its
neighbors, an untried higher dose being preferred, and a tie is broken
at random: `next_dose` then holds all tied doses. The maximum number of
cohorts is not checked.
[`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md)
gives the limits of the decision in advance for every number of
patients.

When the design calls for an escalation and no higher dose is
admissible, the next cohort stays at the current dose, even when its
response data exclude it; when its DLT data exclude it, the next cohort
goes to the highest admissible dose below it.

## References

Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
Bayesian optimal interval design for optimal dose-finding accounting for
ordinal graded efficacy and toxicity in early clinical trials.
Biometrical Journal, 64(7), 1178-1191.
[doi:10.1002/bimj.202100263](https://doi.org/10.1002/bimj.202100263)

## See also

[`sim_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md),
[`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Six patients at dose 1 and three at dose 2, of five doses
n_grade <- cbind(c(5, 1, 0, 0), c(1, 1, 1, 0), 0, 0, 0)
n_resp_grade <- cbind(c(5, 1, 0), c(1, 1, 1), 0, 0, 0)
gboin_et_next(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
              n_grade = n_grade, n_resp_grade = n_resp_grade, current = 2,
              score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5))
#> gBOIN-ET design: dose for the next cohort
#>   target toxicity score : 0.3133
#>   target efficacy score : 0.6333
#>   toxicity score        : low at most 0.141, high at least 0.373
#>   efficacy score        : above 0.500 for a stay
#> 
#> Decision: stay at dose 2
#>   The mean toxicity score at dose 2 is 0.333, between lambda1 = 0.141 and
#>   lambda2 = 0.373, and the mean efficacy score is 0.556, above eta1 = 0.500:
#>   the rule calls for a stay.
#> 
#>  Dose Patients Tox. score Eff. score Mean tox. Mean eff.        Status
#>     1        6        0.5        1.0     0.056     0.111       treated
#>     2        3        1.5        2.5     0.333     0.556 current, next
#>     3        0        0.0        0.0         -         -   not treated
#>     4        0        0.0        0.0         -         -   not treated
#>     5        0        0.0        0.0         -         -   not treated
```
