# Operating Characteristics of Two-Stage BF-BOIN-ET Across Scenarios

Run
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)
for several scenarios of DLT and response probabilities with the same
design and collect the results in one table.

## Usage

``` r
sim_two_stage_bf_boin_et_multi(
  target,
  target_resp,
  scenarios,
  boundary,
  window,
  accrual_rate,
  n_escalation = 36,
  cohort_size = 3,
  resp_window = window,
  accrual = c("uniform", "exponential", "fixed"),
  event_time = c("weibull", "uniform"),
  late_fraction = 0.5,
  resp_late_fraction = 0.5,
  resp_cor = 0,
  n_trials = 10000,
  start_dose = 1,
  n_earlystop = 12,
  n_elimination = 6,
  backfill = c("utility", "equal"),
  backfill_extension = 0,
  n_candidates = 2,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  cutoff_eli = 0.95,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0,
  bfboinet_compatible = FALSE,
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

  Numeric scalar. Minimum response probability required. The backfill
  doses start from the lowest dose whose response rate reaches the
  boundary `eta1` derived from it.

- scenarios:

  List of scenarios. Each element is a list with the components `p_true`
  and `p_resp`, and optionally `name`. Names of the list are used when
  `name` is absent. All scenarios must have the same number of doses.

- boundary:

  The stopping boundaries of Stage 2: the result of
  [`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md),
  or a data frame with its columns `n`, `futility_resp`, `futility_tox`,
  `efficacy_resp` and `efficacy_tox`, one row per look.

- window:

  Numeric scalar. Length of the DLT assessment window.

- accrual_rate:

  Numeric scalar. Average number of patients arriving per unit of time,
  in the same unit as `window`. The `accrual` argument of the 'boinet'
  package is the average time between arrivals, its inverse.

- n_escalation:

  Integer scalar. Maximum number of patients in the escalation cohorts
  of Stage 1. Defaults to 36.

- cohort_size:

  Integer scalar. Number of patients in an escalation cohort. Defaults
  to 3. A cohort is smaller when fewer patients are missing to
  `n_earlystop` at the dose or to `n_escalation`.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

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
  patient. Defaults to 0, the main setting of Takeda et al. (2026), who
  used 0.2 in a sensitivity analysis.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- start_dose:

  Integer scalar. Dose level for the first cohort. Defaults to 1.

- n_earlystop:

  Integer scalar. Maximum number of patients at a dose in Stage 1, dose
  escalation and backfill together. It must be below the number of
  patients at the first look of `boundary`. Defaults to 12.

- n_elimination:

  Integer scalar. Number of patients a dose needs before it can be
  excluded in Stage 1. Defaults to 6.

- backfill:

  Character scalar. Dose of a backfilled patient among the backfill
  doses with room: the one with the highest utility (`"utility"`, the
  default, the Proposed-U design of the article) or one chosen with
  equal probability (`"equal"`, the Proposed-E design).

- backfill_extension:

  Numeric scalar. Time, in the unit of `window`, during which
  backfilling may continue after the end of the escalation. Defaults to
  0, as in the simulations of the article, which allows it to continue.

- n_candidates:

  Integer scalar of at least 2. Number of doses taken to Stage 2: the
  estimated MTD and the doses below it with the highest utilities.
  Defaults to 2.

- p_saf:

  Numeric scalar or `NULL`. Highest DLT probability deemed
  subtherapeutic, used for the escalation boundary. Defaults to
  `0.6 * target`.

- p_tox:

  Numeric scalar or `NULL`. Lowest DLT probability deemed overly toxic,
  used for the de-escalation boundary. Defaults to `1.4 * target`.

- p_saf_resp:

  Numeric scalar or `NULL`. Response probability deemed subtherapeutic,
  used for the response boundary. Defaults to `0.6 * target_resp`.

- cutoff_eli:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded, together with every higher dose, when the posterior
  probability that its DLT rate exceeds `target` is above this cutoff.
  Defaults to 0.95.

- psi00, psi11:

  Numeric scalars. Scores of a patient without DLT or response and of a
  patient with both, which define, with `psi_resp_no_dlt` and
  `psi_dlt_no_resp`, the utility used to choose the backfill dose and
  the OBD. Default to 40 and 60.

- psi_resp_no_dlt, psi_dlt_no_resp:

  Numeric scalars. Scores of a patient with a response and no DLT and of
  a patient with a DLT and no response. Default to 100 and 0. The
  'bfboinet' package calls them `ppsi10` and `ppsi01`.

- bfboinet_compatible:

  Logical scalar. Follow `get.oc.backboinet_rp2()` of the 'bfboinet'
  package, with which the tables of the article were made, where it
  departs from the article, see Details. Defaults to `FALSE`.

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

An object of class `two_stage_bf_boin_et_oc_multi`, which is a list with
components

- results:

  Named list of `two_stage_bf_boin_et_oc` objects, one per scenario.

- summary_table:

  Data frame with ten rows per scenario, as shown by
  [`print.two_stage_bf_boin_et_oc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.two_stage_bf_boin_et_oc_multi.md).

- scenario_names:

  Character vector of scenario names.

- n_doses:

  Number of doses.

- call:

  The matched call.

## Details

Every scenario is simulated with the same `seed`.

## See also

[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)

## Examples

``` r
boundary <- two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
  looks = c(18, 24, 30, 36)
)
# Scenarios 1 and 7 of Takeda et al. (2026)
scenarios <- list(
  "Scenario 1" = list(p_true = c(0.02, 0.05, 0.07, 0.10, 0.15),
                      p_resp = c(0.05, 0.08, 0.15, 0.30, 0.45)),
  "Scenario 7" = list(p_true = c(0.10, 0.15, 0.25, 0.35, 0.45),
                      p_resp = c(0.25, 0.45, 0.35, 0.30, 0.25))
)
res <- sim_two_stage_bf_boin_et_multi(
  target = 0.30, target_resp = 0.25, scenarios = scenarios,
  boundary = boundary, window = 1, accrual_rate = 3, n_trials = 200,
  seed = 123
)
res
#> Two-stage BF-BOIN-ET operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials each          : 200
#>   Stage 1              : 36 patients in cohorts of 3, 12 per dose with backfill
#>   backfill dose        : highest utility
#>   Stage 2              : 2 doses, looks at 18/24/30/36 patients
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>    Scenario                          Item  DL1  DL2  DL3  DL4  DL5
#>  Scenario 1             True DLT rate (%)  2.0  5.0  7.0 10.0 15.0
#>                    True response rate (%)  5.0  8.0 15.0 30.0 45.0
#>                          OBD selected (%)  0.0  0.0  1.5 19.5 74.0
#>             OBD with efficacy claimed (%)  0.0  0.0  1.0 19.5 73.0
#>                          Patients treated  5.3  5.9  8.5 14.5 18.7
#>                       Patients in Stage 1  4.2  4.7  6.0  8.0 11.1
#>                       Patients backfilled  1.0  1.0  2.0  3.7  1.7
#>                       Patients in Stage 2  1.1  1.2  2.5  6.6  7.5
#>                         Patients with DLT  0.1  0.3  0.6  1.5  3.0
#>                    Patients with response  0.3  0.5  1.4  4.4  8.4
#>  Scenario 7             True DLT rate (%) 10.0 15.0 25.0 35.0 45.0
#>                    True response rate (%) 25.0 45.0 35.0 30.0 25.0
#>                          OBD selected (%)  9.5 73.5 12.0  2.0  0.0
#>             OBD with efficacy claimed (%)  8.5 73.5 11.5  2.0  0.0
#>                          Patients treated 13.3 17.8 12.4  7.6  2.5
#>                       Patients in Stage 1  8.5 11.1  8.5  5.4  2.2
#>                       Patients backfilled  3.8  5.2  2.3  0.5  0.1
#>                       Patients in Stage 2  4.7  6.7  3.9  2.2  0.4
#>                         Patients with DLT  1.2  2.8  3.2  2.6  1.1
#>                    Patients with response  3.4  8.4  4.3  2.2  0.7
#>  Total / No OBD
#>                
#>                
#>             5.0
#>                
#>            52.9
#>            33.9
#>             9.5
#>            18.9
#>             5.5
#>            15.1
#>                
#>                
#>             3.0
#>                
#>            53.5
#>            35.7
#>            11.8
#>            17.8
#>            10.9
#>            19.1
```
