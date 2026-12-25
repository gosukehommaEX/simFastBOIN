# Next Dose in a TITE-gBOIN-ET Trial

Decide the dose of the next cohort of a trial run with the time-to-event
generalized BOIN-ET (TITE-gBOIN-ET) design of Takeda, Yamaguchi, Taguri
and Morita (2023), for toxicity and efficacy outcomes with several
categories, from the entry and event times of the patients so far. The
rules are those of
[`sim_tite_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
tite_gboin_et_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  score,
  score_resp,
  window,
  resp_window = window,
  min_completed_share = 0.5,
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

- patients:

  Data frame with one row per patient and the columns of
  [`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md),
  `tox_time` and `resp_time` being the times of the toxicity event and
  of the efficacy event, and

  `tox_grade`

  :   Toxicity category of a patient with a toxicity event: 2, 3, ...,
      the position of its score in `score`. The first category is that
      of the patients without an event.

  `resp_grade`

  :   The same for the efficacy category and `score_resp`.

  The two columns are read for the patients with an event only.

- time:

  Numeric scalar. The time of the decision, on the clock of `patients`.

- n_doses:

  Integer scalar. Number of doses of the trial.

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

- window:

  Numeric scalar. Length of the DLT assessment window.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

- min_completed_share:

  Numeric scalar from 0 to 1. Share of the patients at the current dose
  who must have finished both assessments before the next decision; the
  decision waits until then. Defaults to 0.5, the rule of the 'boinet'
  package. Takeda et al. (2020) did not wait in their simulations, which
  is `min_completed_share = 0`, and recommended such a rule when the
  accrual is fast.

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
`tox_mean` and `resp_mean`, in which a pending patient counts by the
fraction of the window followed. `ess_tox` and `ess_resp` are the
numbers of patients counted in that way, the effective sample sizes of
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md).

## Details

The rules are those of
[`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md)
with the mean normalized scores in the place of the DLT and response
rates.
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
gives the limits of the decision in advance for every total score.

## References

Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
design to accelerate dose-finding accounting for ordinal graded efficacy
and toxicity outcomes. Biometrical Journal, 65(7), 2200265.
[doi:10.1002/bimj.202200265](https://doi.org/10.1002/bimj.202200265)

## See also

[`sim_tite_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md),
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
patients <- data.frame(
  dose       = c(1, 1, 1, 2, 2, 2),
  cohort     = c(1, 1, 1, 2, 2, 2),
  enter      = c(0, 10, 20, 60, 70, 80),
  tox_time   = c(NA, 15, NA, NA, 75, NA),
  tox_grade  = c(NA, 2, NA, NA, 3, NA),
  resp_time  = c(NA, 30, NA, 85, 90, NA),
  resp_grade = c(NA, 2, NA, 2, 3, NA)
)
tite_gboin_et_next(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
                   patients = patients, time = 100, n_doses = 5,
                   score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
                   window = 30, resp_window = 45)
#> TITE-gBOIN-ET design: dose for the next cohort
#>   target toxicity score : 0.3133
#>   target efficacy score : 0.6333
#>   toxicity score        : low at most 0.141, high at least 0.373
#>   efficacy score        : above 0.500 for a stay
#>   time                  : 100
#> 
#> Decision: stay at dose 2
#>   The mean toxicity score at dose 2 is 0.250, between lambda1 = 0.141 and
#>   lambda2 = 0.373, and the mean efficacy score is 0.682, above eta1 = 0.500:
#>   the rule calls for a stay.
#> 
#>  Dose Patients Pending Tox. score Eff. score Mean tox. Mean eff.        Status
#>     1        3       0        0.5        1.0     0.111     0.222       treated
#>     2        3       1        1.0        2.5     0.250     0.682 current, next
#>     3        0       0        0.0        0.0         -         -   not treated
#>     4        0       0        0.0        0.0         -         -   not treated
#>     5        0       0        0.0        0.0         -         -   not treated
```
