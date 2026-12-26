# Operating Characteristics of the MAB-BOIN Design

Simulate trials of the multi-armed bandits backfill BOIN (MAB-BOIN)
design of Kojima and Takeda (2026) under one scenario of DLT and
response probabilities. The dose escalation is that of BOIN. The
patients who arrive while a cohort is assessed for DLT are backfilled
one by one to the safe dose chosen by a multi-armed bandit algorithm
from the responses observed so far. The function selects the optimal
biological dose (OBD) of each trial and summarizes how often each dose
is selected, how many patients are treated and backfilled at each dose,
and how long the trials last.

## Usage

``` r
sim_mab_boin(
  target,
  target_resp,
  p_true,
  p_resp,
  n_cohort,
  cohort_size,
  window,
  accrual_rate,
  resp_window = window,
  algorithm = c("epsilon_greedy", "ucb", "thompson"),
  safe_range = c("interim", "below"),
  require_response = FALSE,
  accrual = c("uniform", "exponential", "fixed"),
  event_time = c("weibull", "uniform"),
  late_fraction = 0.5,
  resp_late_fraction = 0.5,
  resp_cor = 0.2,
  n_trials = 10000,
  start_dose = 1,
  n_earlystop = 12,
  n_elimination = 6,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.95,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0,
  backfill_extension = 0,
  keep_trials = FALSE,
  verbose = FALSE,
  seed = 123,
  paired = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability.

- target_resp:

  Numeric scalar. Lowest response probability of interest. A dose is
  excluded when its response rate is likely below it.

- p_true:

  Numeric vector. True DLT probability at each dose level, in increasing
  dose order.

- p_resp:

  Numeric vector of the same length as `p_true`. True response
  probability at each dose level.

- n_cohort:

  Integer scalar. Number of cohorts in a trial.

- cohort_size:

  Integer scalar or vector. Number of patients per cohort. A scalar is
  used for every cohort. A vector shorter than `n_cohort` is padded with
  its last element and a longer one is truncated.

- window:

  Numeric scalar. Length of the DLT assessment window.

- accrual_rate:

  Numeric scalar. Average number of patients arriving per unit of time,
  in the same unit as `window`. The `accrual` argument of the 'boinet'
  package is the average time between arrivals, its inverse.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

- algorithm:

  Character string. Algorithm that chooses the backfill dose:
  `"epsilon_greedy"` (the default) for the highest posterior mean of the
  response rate, `"ucb"` for the highest upper confidence bound, and
  `"thompson"` for the highest of one draw from the posterior
  distribution of the response rate of every candidate dose.

- safe_range:

  Character string. Highest dose open to backfilling. With `"interim"`
  (the default), the rule of the article, the DLT rate at the current
  dose is evaluated when the patient arrives, and the highest safe dose
  is the current dose, the dose below it or the dose two levels below it
  when that rate calls for an escalation, a stay or a de-escalation.
  With `"below"`, every dose below the current dose is safe, whatever
  the interim DLT rate; see Details.

- require_response:

  Logical scalar. Backfill only once a response has been observed at one
  of the safe doses. Defaults to `FALSE`.

- accrual:

  Character scalar. Distribution of the times between arrivals:
  `"uniform"` (the default, as in 'boinet') on `(0, 2 / accrual_rate)`,
  `"exponential"` for a Poisson process, or `"fixed"` for arrivals
  exactly `1 / accrual_rate` apart.

- event_time:

  Character scalar. Distribution of the times to DLT and to response:
  `"weibull"` (the default), with the share of the events in the second
  half of the window set by `late_fraction` and `resp_late_fraction`, or
  `"uniform"` on `(0, window / p)` for an event of probability `p`. With
  `"weibull"` the probabilities must be below 1.

- late_fraction:

  Numeric scalar strictly between 0 and 1. Share of the DLTs that occur
  in the second half of the DLT window under the Weibull distribution.
  Defaults to 0.5.

- resp_late_fraction:

  Numeric scalar strictly between 0 and 1. The same for the responses.
  Defaults to 0.5.

- resp_cor:

  Numeric scalar strictly between -1 and 1. Correlation of the Gaussian
  copula that links the time to DLT and the time to response of a
  patient. Defaults to 0.2, the default of the 'boinet' package.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- start_dose:

  Integer scalar. Dose level for the first cohort. Defaults to 1.

- n_earlystop:

  Integer scalar. Number of patients at a dose, dose escalation and
  backfill together, that closes it to backfilling, and that ends the
  trial when it is reached at the current dose and the decision would
  keep the trial there. Defaults to 12, the value of Kojima and Takeda
  (2026).

- n_elimination:

  Integer scalar. Number of patients a dose needs before it can be
  excluded. Defaults to 6.

- p_saf:

  Numeric scalar or `NULL`. Highest DLT probability deemed
  subtherapeutic, used for the escalation boundary. Defaults to
  `0.6 * target`.

- p_tox:

  Numeric scalar or `NULL`. Lowest DLT probability deemed overly toxic,
  used for the de-escalation boundary. Defaults to `1.4 * target`.

- cutoff_eli:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded, together with every higher dose, when the posterior
  probability that its DLT rate exceeds `target` is above this cutoff.
  Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. Such a dose is excluded alone when the posterior
  probability that its response rate is below `target_resp` is above
  this cutoff. Defaults to 0.95.

- psi00, psi11:

  Numeric scalars. Scores of a patient without DLT or response and of a
  patient with both, which define, with `psi_resp_no_dlt` and
  `psi_dlt_no_resp`, the utility used to choose the backfill dose and
  the OBD. Default to 40 and 60.

- psi_resp_no_dlt, psi_dlt_no_resp:

  Numeric scalars. Scores of a patient with a response and no DLT and of
  a patient with a DLT and no response. Default to 100 and 0. The
  'bfboinet' package calls them `ppsi10` and `ppsi01`.

- backfill_extension:

  Numeric scalar. Time, in the unit of `window`, during which
  backfilling continues once the DLT outcomes of the last cohort are
  known. Defaults to 0.

- keep_trials:

  Logical scalar. Keep the simulated trials and the selected OBDs in the
  result. Defaults to `FALSE`.

- verbose:

  Logical scalar. Report progress with messages. Defaults to `FALSE`.

- seed:

  Integer scalar or `NULL`. Random seed. When `NULL` the current state
  of the random number generator is used. The state of the calling
  session is restored on exit. Defaults to 123.

- paired:

  Logical scalar. Give each simulated patient the same latent outcomes
  whatever the design, so that designs simulated with the same `seed`
  can be compared with few trials, see
  [`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md).
  Defaults to `FALSE`.

## Value

An object of class `mab_boin_oc`, which is a list with the components of
the result of
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
except `eta1`, and with

- design:

  `"MAB-BOIN"`.

- algorithm:

  The algorithm that chooses the backfill dose.

## Details

A cohort is treated at the current dose, and the next cohort starts with
the first patient who arrives once the DLT window of the last patient of
the cohort has ended or every patient of the cohort has had a DLT. The
decision compares the DLT rate at the current dose, dose escalation and
backfill together, with the boundaries `lambda1` and `lambda2` of BOIN.
A patient whose assessment is still running counts by the fraction of
the window followed so far, for the DLT rate and for the response rate.

A patient who arrives in between is backfilled at once. The candidates
are the doses from the lowest dose to the highest safe dose
(`safe_range`) that have patients, fewer than `n_earlystop` of them, and
are not excluded. With \\x_j\\ responses observed among an effective
number of \\n_j\\ patients at dose \\j\\, and a uniform prior for the
response rate, the patient goes to the candidate with the highest value
of

- `"epsilon_greedy"`: \\(x_j + 1) / (n_j + 2)\\, the posterior mean;

- `"ucb"`: the posterior mean plus \\\sqrt{\log(N) / (2 n_j)}\\, where
  \\N\\ is the sum of the \\n_j\\ over the candidates (\\\log(N)\\
  counts as 0 when \\N \< 1\\), as in the worked example of the article,
  whose text defines \\N\\ as the total number of patients treated;

- `"thompson"`: a draw from \\Beta(x_j + 1, n_j - x_j + 1)\\.

Ties go to the higher dose, the values being compared after rounding to
ten decimals. The article calls the first algorithm epsilon-greedy and
gives it no random exploration, so there is no epsilon to set. When no
dose is a candidate the patient is not enrolled.

Once a dose has `n_elimination` patients it is excluded, with every
higher dose, by its DLT data, or alone by its response data, for the
rest of the trial. The patients still under assessment count for this as
patients without the event, so that a dose can be excluded early when
the responses are assessed for a long time. The exclusions, the moves of
the dose escalation past an excluded dose, the end of the trial and the
selection of the OBD (the admissible dose up to the estimated MTD with
the highest utility) follow
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
whose engine the function uses; the article does not describe them in
full. There are two points to note:

- When the decision is to escalate, no higher dose is admissible and the
  response data exclude the current dose, the trial stops, because the
  exclusion is meant to keep patients away from such a dose. This gives
  one more `stop_reason`, `"no_higher_admissible_dose"`.
  [`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)
  stays at the dose, as the 'bfboinet' package does.

- The OBD is selected from the outcomes known at the last decision, as
  in 'bfboinet'. The article selects it at the end of the trial. The
  DLTs and responses that come after the last decision do not count
  here, which matters most when the responses are assessed for a long
  time.

The article states the rule of `safe_range = "interim"` and applies it
in its worked example, where patients are backfilled at the current dose
and before any response has been observed. Its tables of operating
characteristics, however, are reproduced with `safe_range = "below"`,
`require_response = TRUE` and `backfill_extension = 100`, the rules of
the 'bfboinet' package for the backfill doses, and not with the
defaults. `inst/reproduce/reproduce_Kojima2026.R` makes the comparison.

The article has a fourth algorithm, Thompson sampling from a logistic
model of the response rate with a quadratic term. It is not available
here, because the article and its supplement give the form of the prior
distribution of the model, a multivariate normal one, but neither its
parameters nor the method of sampling. The article found no clear gain
from it.

## References

Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
optimal interval design. Journal of Biopharmaceutical Statistics, 36(6),
1699-1712.
[doi:10.1080/10543406.2025.2602463](https://doi.org/10.1080/10543406.2025.2602463)

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. Pharmaceutical Statistics, 24, e2470.
[doi:10.1002/pst.2470](https://doi.org/10.1002/pst.2470)

## See also

[`sim_mab_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin_multi.md),
[`mab_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md),
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)

## Examples

``` r
# Scenario 2 of Kojima and Takeda (2026): windows of 30 and 45 days, one
# patient every ten days
oc <- sim_mab_boin(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
  p_resp = c(0.05, 0.25, 0.50, 0.45, 0.40, 0.35),
  n_cohort = 12, cohort_size = 3, window = 30, resp_window = 45,
  accrual_rate = 1 / 10, algorithm = "ucb", n_trials = 300, seed = 123
)
oc
#> MAB-BOIN operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 300
#>   cohorts              : 12 of size 3
#>   patients per dose    : 12 at most with backfill
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   backfill dose        : upper confidence bound, safe doses from the interim DLT rate
#> 
#>                        DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#> True DLT rate (%)      5.0 10.0 15.0 20.0 25.0 30.0               
#> True response rate (%) 5.0 25.0 50.0 45.0 40.0 35.0               
#> OBD selected (%)       2.3 13.0 60.7 17.3  4.3  1.3            1.0
#> Patients treated       9.3 10.5 11.5  9.8  7.7  4.3           53.0
#> Patients backfilled    5.7  5.8  5.6  3.7  1.8  0.6           23.2
#> Patients with DLT      0.4  1.0  1.6  1.9  2.0  1.3            8.2
#> Patients with response 0.5  2.6  5.7  4.3  3.1  1.5           17.6
#> 
#> Trials stopped early: 0%
#> Average trial duration: 582
```
