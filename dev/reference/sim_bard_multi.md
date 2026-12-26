# Operating Characteristics of the BARD Design Across Several Scenarios

Run
[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md)
for several scenarios of DLT and response probabilities with the same
design and collect the results in one table.

## Usage

``` r
sim_bard_multi(
  target,
  scenarios,
  n_cohort,
  cohort_size,
  window,
  accrual_rate,
  n2 = 40,
  covariate_effects = c(1.7, -1.5, 0.4),
  covariate_prob = 0.5,
  covariate_balanced = c(TRUE, TRUE, FALSE),
  randomization = c("minimization", "simple"),
  prob_min = 0.95,
  backfill = TRUE,
  combine_stages = TRUE,
  obd_rule = c("margin", "utility"),
  margin = 0.05,
  utility = c(0, 30, 50, 100),
  tox_upper = target + 0.05,
  resp_lower = 0.2,
  cutoff_tox = 0.9,
  cutoff_resp = 0.95,
  prior_tox = c(1, 1),
  prior_resp = c(1, 1),
  n_cap = 12,
  backfill_dose = c("highest", "lowest"),
  conflict_dose = c("highest", "lowest"),
  no_slot = c("wait", "leave"),
  accrual = c("exponential", "uniform", "fixed"),
  dlt_time = c("weibull", "uniform"),
  late_fraction = 0.5,
  resp_window = window,
  resp_late_fraction = 0.5,
  resp_cor = 0,
  n_trials = 10000,
  start_dose = 1,
  n_earlystop = 18,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  extrasafe = FALSE,
  offset = 0.05,
  stay_on_1_of_3 = FALSE,
  bound_mtd = FALSE,
  mtd_max_estimate = NULL,
  min_mtd_sample = 1,
  n_earlystop_rule = c("with_stay", "simple"),
  keep_trials = FALSE,
  verbose = FALSE,
  seed = 123,
  paired = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability of the first stage, for example
  0.25.

- scenarios:

  A list of scenarios. Each element is a list with a `p_true` vector of
  true DLT probabilities, a `p_resp` vector of true response
  probabilities of the same length and optionally a `name`; without a
  name the list names are used, or "Scenario 1", "Scenario 2" and so on.
  Every scenario must have the same number of doses.

- n_cohort:

  Integer scalar. Number of cohorts in the dose escalation.

- cohort_size:

  Integer scalar or vector. Number of patients per cohort of the dose
  escalation. A scalar is used for every cohort. A vector shorter than
  `n_cohort` is padded with its last element and a longer one is
  truncated.

- window:

  Numeric scalar. Length of the DLT assessment window.

- accrual_rate:

  Numeric scalar. Average number of patients arriving per unit of time,
  in the same unit as `window`.

- n2:

  Even integer scalar. Number of patients at the two doses at the end of
  the trial, \\N_2\\ of the article, those of the first stage included
  when `combine_stages = TRUE`. Defaults to 40.

- covariate_effects:

  Numeric vector. Log odds ratio of a response for each binary
  prognostic factor. Defaults to `c(1.7, -1.5, 0.4)`, the values of the
  article.

- covariate_prob:

  Numeric scalar or a vector with one element per factor. Probability
  that a patient has the factor. Defaults to 0.5.

- covariate_balanced:

  Logical vector with one element per factor. Whether the factor is
  known and enters the minimization. Defaults to `c(TRUE, TRUE, FALSE)`,
  two known factors and an unknown one, as in the article.

- randomization:

  Character scalar. How the patients of the second stage are assigned to
  the two doses: `"minimization"` (the default), minimization given the
  patients of the first stage; or `"simple"`, a random order that gives
  both doses `n2 / 2` patients in the end.

- prob_min:

  Numeric scalar. Probability \\r\\ that a patient is assigned to the
  dose that leaves the smaller imbalance, from 0.5 to 1. Defaults to
  0.95.

- backfill:

  Logical scalar. Backfill lower doses in the first stage. With `FALSE`
  the first stage is a BOIN design. Defaults to `TRUE`.

- combine_stages:

  Logical scalar. Count the patients of the first stage at the two doses
  in the minimization, in `n2` and in the selection of the OBD. With
  `FALSE`, `n2` new patients are enrolled and only their data are used.
  Defaults to `TRUE`.

- obd_rule:

  Character scalar. The rule whose selection is returned as
  `sel_percent`, which
  [`oc_results`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_results.md)
  and
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
  use: `"margin"` (the default), the difference between the response
  rates, or `"utility"`. The results of both rules are always returned.

- margin:

  Numeric scalar. Non-inferiority margin \\\delta\\ of the response
  rate. The lower dose is selected when its response rate is at most
  this much below that of the higher dose. Defaults to 0.05.

- utility:

  Numeric vector of length four. Utility of the four outcomes, in the
  order of the columns of `n_outcome`. Defaults to `c(0, 30, 50, 100)`,
  the values of the article.

- tox_upper:

  Numeric scalar. Highest acceptable DLT probability in the selection of
  the OBD. Defaults to `target + 0.05`.

- resp_lower:

  Numeric scalar. Lowest acceptable response probability, \\\phi_E\\ of
  the article. Defaults to 0.20.

- cutoff_tox:

  Numeric scalar. A dose is not admissible when the posterior
  probability of a DLT probability above `tox_upper` is above this
  value. Defaults to 0.90.

- cutoff_resp:

  Numeric scalar. A dose is not admissible when the posterior
  probability of a response probability below `resp_lower` is above this
  value. Defaults to 0.95.

- prior_tox:

  Numeric vector of length two. Beta prior of the DLT probability.
  Defaults to `c(1, 1)`.

- prior_resp:

  Numeric vector of length two. Beta prior of the response probability.
  Defaults to `c(1, 1)`.

- n_cap:

  Integer scalar. A dose is no longer backfilled once this many patients
  have been treated at it; the article counts the patients who can be
  evaluated. Not used when `backfill = FALSE`. Defaults to 12.

- backfill_dose:

  Character scalar. Which dose receives a backfill patient when several
  are open: `"highest"` (the default, as in both articles) or
  `"lowest"`.

- conflict_dose:

  Character scalar. When the data of several backfilled doses conflict
  with those of the current dose, which of them anchors the pooled
  estimate: `"highest"` (the default here, following Zhao et al., 2024)
  or `"lowest"` (the default of
  [`be_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_simulate.md),
  following Chen et al., 2026). See the details.

- no_slot:

  Character scalar. What happens to a patient who arrives when neither
  the dose escalation nor any backfill dose can take a patient: `"wait"`
  (the default), the patient waits and is treated as soon as one can, as
  in
  [`tite_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_simulate.md);
  or `"leave"`, the patient is turned away and the trial waits for the
  next arrival.

- accrual:

  Character scalar. Distribution of the times between arrivals:
  `"exponential"` (the default) for a Poisson process, `"uniform"` for a
  uniform distribution on `(0, 2 / accrual_rate)`, or `"fixed"` for
  arrivals exactly `1 / accrual_rate` apart.

- dlt_time:

  Character scalar. Distribution of the time to DLT within the window,
  and of the time to response within the response window: `"weibull"`
  (the default) or `"uniform"`.

- late_fraction:

  Numeric scalar strictly between 0 and 1. Share of the DLTs that occur
  in the second half of the assessment window under the Weibull
  distribution. Defaults to 0.5.

- resp_window:

  Numeric scalar. Length of the window within which a response is
  observed. Defaults to `window`.

- resp_late_fraction:

  Numeric scalar strictly between 0 and 1. Share of the responses that
  occur in the second half of the response window under the Weibull
  distribution. Defaults to 0.5.

- resp_cor:

  Numeric scalar strictly between -1 and 1. Correlation of the Gaussian
  copula that links the DLT and the response of a patient; a positive
  value makes a response more likely in a patient with a DLT. Defaults
  to 0, independence.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- start_dose:

  Integer scalar. Dose level for the first cohort. Defaults to 1.

- n_earlystop:

  Integer scalar. The trial stops once this many patients, backfilled
  ones included, have been treated at the current dose and the design
  would stay there. Defaults to 18.

- p_saf:

  Numeric scalar. Highest DLT probability deemed subtherapeutic.
  Defaults to `0.6 * target`.

- p_tox:

  Numeric scalar. Lowest DLT probability deemed overly toxic. Defaults
  to `1.4 * target`.

- cutoff_eli:

  Numeric scalar. Posterior probability cutoff for dose elimination.
  Defaults to 0.95.

- extrasafe:

  Logical scalar. Apply the stricter safety stopping rule at the lowest
  dose. Defaults to `FALSE`.

- offset:

  Numeric scalar between 0 and 0.5. Amount by which `cutoff_eli` is
  relaxed for the safety stopping rule. Defaults to 0.05.

- stay_on_1_of_3:

  Logical scalar. When `TRUE`, one DLT out of three patients leads to
  staying rather than de-escalating, in every use of the decision table.
  Zhao et al. (2024) use this modification in their main simulation.
  Defaults to `FALSE`. See
  [`boin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md).

- bound_mtd:

  Logical scalar. Require the isotonic estimate at the selected dose to
  be at or below the de-escalation boundary. Defaults to `FALSE`.

- mtd_max_estimate:

  Numeric scalar or `NULL`. Largest isotonic estimate a dose may have
  and still be selected as the MTD. See
  [`sim_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md).

- min_mtd_sample:

  Integer scalar. Smallest number of patients a dose must have received
  to be eligible as the MTD. Defaults to 1.

- n_earlystop_rule:

  Character scalar, either `"with_stay"` or `"simple"`. See
  [`boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md).

- keep_trials:

  Logical scalar. Keep the trial by trial data. Defaults to `FALSE`.

- verbose:

  Logical scalar. Report progress while the simulation runs. Defaults to
  `FALSE`.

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

An object of class `bard_oc_multi`, which is a list with components

- results:

  Named list of `bard_oc` objects, one per scenario.

- summary_table:

  Data frame with eleven rows per scenario, as shown by
  [`print.bard_oc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.bard_oc_multi.md).

- scenario_names:

  Character vector of scenario names.

- n_doses:

  Number of doses.

- call:

  The matched call.

## Details

Every scenario is simulated with the same `seed`, so that a scenario
gives the same result here and in
[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md).

## See also

[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md)

## Examples

``` r
# Scenarios 2 and 6 of Zhao et al. (2025)
scenarios <- list(
  "Scenario 2" = list(p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
                      p_resp = c(0.152, 0.181, 0.349, 0.439, 0.519)),
  "Scenario 6" = list(p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
                      p_resp = c(0.181, 0.349, 0.349, 0.359, 0.359))
)
res <- sim_bard_multi(
  target = 0.25, scenarios = scenarios, n_cohort = 10, cohort_size = 3,
  window = 1, accrual_rate = 3, n_earlystop = 9, stay_on_1_of_3 = TRUE,
  accrual = "uniform", no_slot = "leave", n_trials = 200, seed = 123
)
res
#> BARD operating characteristics across 2 scenarios
#>   target DLT rate      : 0.25
#>   trials each          : 200
#>   lambda_e / lambda_d  : 0.1968 / 0.2984
#>   Stage 1              : up to 30 patients, backfill up to 12 per dose
#>   Stage 2              : 40 patients with those of Stage 1
#>   randomization        : minimization with probability 0.95
#> 
#>    Scenario                     Item  DL1  DL2  DL3  DL4  DL5 Total / None
#>  Scenario 2        True DLT rate (%)  4.0 12.0 25.0 43.0 63.0             
#>               True response rate (%) 15.2 18.1 34.9 43.9 51.9             
#>                     MTD selected (%)  3.5 29.0 59.0  8.0  0.5          0.0
#>             OBD by response rate (%) 23.0 25.0 47.5  4.5  0.0          0.0
#>                   OBD by utility (%) 22.0 26.0 47.0  4.5  0.5          0.0
#>                     Patients treated  9.9 18.6 14.7  4.1  0.3         47.7
#>                  Patients in Stage 1  6.6 11.3  9.8  3.4  0.3         31.3
#>                  Patients backfilled  2.3  3.6  1.7  0.2  0.0          7.8
#>                  Patients in Stage 2  3.3  7.3  5.0  0.8  0.1         16.4
#>                    Patients with DLT  0.4  2.3  3.7  1.7  0.2          8.2
#>               Patients with response  1.5  3.3  4.9  1.8  0.1         11.7
#>  Scenario 6        True DLT rate (%)  4.0 12.0 25.0 43.0 63.0             
#>               True response rate (%) 18.1 34.9 34.9 35.9 35.9             
#>                     MTD selected (%)  3.5 28.5 61.5  6.5  0.0          0.0
#>             OBD by response rate (%)  9.5 65.0 22.5  2.5  0.0          0.5
#>                   OBD by utility (%)  9.5 67.5 20.5  2.0  0.0          0.5
#>                     Patients treated 10.3 18.8 14.9  3.9  0.3         48.1
#>                  Patients in Stage 1  7.0 12.1  9.9  3.2  0.3         32.5
#>                  Patients backfilled  2.7  4.2  1.8  0.2  0.0          8.9
#>                  Patients in Stage 2  3.3  6.6  5.0  0.6  0.0         15.6
#>                    Patients with DLT  0.4  2.3  3.8  1.6  0.2          8.4
#>               Patients with response  1.8  6.7  5.1  1.4  0.1         15.1
```
