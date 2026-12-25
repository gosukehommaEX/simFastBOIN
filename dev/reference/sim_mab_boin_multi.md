# Operating Characteristics of the MAB-BOIN Design Across Scenarios

Run
[`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md)
for several scenarios of DLT and response probabilities with the same
design and collect the results in one table.

## Usage

``` r
sim_mab_boin_multi(
  target,
  target_resp,
  scenarios,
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

- scenarios:

  List of scenarios. Each element is a list with the components `p_true`
  and `p_resp`, and optionally `name`. Names of the list are used when
  `name` is absent. All scenarios must have the same number of doses.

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

An object of class `mab_boin_oc_multi`, which is a list with components

- results:

  Named list of `mab_boin_oc` objects, one per scenario.

- summary_table:

  Data frame with seven rows per scenario, as shown by
  [`print.mab_boin_oc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.mab_boin_oc_multi.md).

- scenario_names:

  Character vector of scenario names.

- n_doses:

  Number of doses.

- call:

  The matched call.

## Details

Every scenario is simulated with the same `seed`.

## See also

[`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md)

## Examples

``` r
scenarios <- list(
  "Example" = list(p_true = c(0.03, 0.05, 0.20, 0.22, 0.45),
                   p_resp = c(0.05, 0.10, 0.50, 0.68, 0.70)),
  "Plateau" = list(p_true = c(0.05, 0.10, 0.15, 0.30, 0.45),
                   p_resp = c(0.10, 0.30, 0.45, 0.50, 0.52))
)
res <- sim_mab_boin_multi(
  target = 0.30, target_resp = 0.25, scenarios = scenarios,
  n_cohort = 10, cohort_size = 3, window = 1, accrual_rate = 3,
  n_trials = 200, seed = 123
)
res
#> MAB-BOIN operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials each          : 200
#>   backfill dose        : epsilon-greedy
#>   cohorts              : 10 of size 3
#> 
#>  Scenario                   Item  DL1  DL2  DL3  DL4  DL5 Total / No OBD
#>   Example      True DLT rate (%)  3.0  5.0 20.0 22.0 45.0               
#>           True response rate (%)  5.0 10.0 50.0 68.0 70.0               
#>                 OBD selected (%)  1.0  3.0 45.0 44.0  7.0            0.0
#>                 Patients treated  9.8 10.3 11.9  9.3  4.7           46.1
#>              Patients backfilled  6.4  5.7  5.2  2.5  0.3           20.0
#>                Patients with DLT  0.3  0.5  2.3  2.0  2.1            7.2
#>           Patients with response  0.5  1.0  6.2  6.3  3.3           17.2
#>   Plateau      True DLT rate (%)  5.0 10.0 15.0 30.0 45.0               
#>           True response rate (%) 10.0 30.0 45.0 50.0 52.0               
#>                 OBD selected (%)  3.5 31.0 43.0 20.5  1.5            0.5
#>                 Patients treated 10.0 11.2 11.8  9.5  3.2           45.7
#>              Patients backfilled  6.2  6.6  4.8  1.6  0.2           19.5
#>                Patients with DLT  0.6  0.9  1.7  2.9  1.4            7.6
#>           Patients with response  1.0  3.6  5.1  4.7  1.6           16.1
```
