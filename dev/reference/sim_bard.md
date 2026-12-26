# Operating Characteristics of the BARD Design

Simulate the seamless two-stage dose optimization design BARD (Backfill
and Adaptive Randomization for Dose Optimization) of Zhao et al. (2025)
many times under one scenario of DLT and response probabilities, and
summarize how often each dose is selected as the optimal biological dose
(OBD), how many patients are treated, how long the trials last and how
well the prognostic factors are balanced between the two doses compared.

## Usage

``` r
sim_bard(
  target,
  p_true,
  p_resp,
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

- p_true:

  Numeric vector. True DLT probability at each dose level, in increasing
  dose order. The probability of a DLT within the assessment window.

- p_resp:

  Numeric vector of the same length as `p_true`. True probability of a
  response within the response window at each dose. A response at or
  below a dose is what makes the dose eligible for backfilling.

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

An object of class `bard_oc`, which is a list with components

- sel_percent:

  Percentage of trials that select each dose as the OBD by `obd_rule`.

- sel_percent_margin, sel_percent_utility:

  The same by each rule.

- percent_no_obd:

  Percentage of trials without an OBD, the same for both rules.

- mtd_percent, percent_no_mtd:

  The same for the MTD of the first stage.

- percent_two_doses, percent_one_dose:

  Percentage of trials whose second stage compares two doses, and of
  those with the MTD at the lowest dose, whose second stage has this
  dose alone.

- n_pts_dose, n_stage1_dose, n_bf_dose, n_stage2_dose:

  Average number of patients at each dose, in the first stage,
  backfilled in the first stage, and enrolled in the second stage. The
  totals begin with `total_`.

- n_tox_dose, n_resp_dose:

  Average number of patients with a DLT and with a response at each
  dose, in both stages.

- duration, duration_stage1, duration_stage2:

  Average duration of the trial and of its stages.

- imbalance:

  Average imbalance of each factor: the absolute difference between the
  two doses in the percentage of patients who have the factor, among the
  patients used for the selection, over the trials with two doses.

- imbalance_allocation:

  Average absolute difference between the numbers of patients at the two
  doses.

- difference:

  Matrix with the bias and the mean squared error of the estimated
  difference, lower dose minus higher dose, in the response rate and in
  the DLT rate.

- intercept:

  Intercept of the logistic model at each dose.

- stage1:

  The first stage as the result of
  [`sim_bf_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md).

- trials:

  When `keep_trials = TRUE`, the trial by trial data: matrices with one
  row per trial and one column per dose (`n_stage1`, `n_bf`, `n_stage2`,
  `n_tox`, `n_resp`), the vectors `mtd`, `obd_margin`, `obd_utility`,
  `duration_stage1` and `duration`, the array `outcome` (trial by dose,
  the lower one first, by outcome in the order of `utility`) with the
  data used for the selection, and the array `with_factor` (trial by
  dose by factor) with the numbers of these patients who have each
  factor.

and `design`, `target`, `p_true`, `p_resp`, `n_doses`, `n_trials`,
`lambda_e`, `lambda_d`, `settings` and `call`.

## Details

**First stage.** A BF-BOIN trial as in
[`sim_bf_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md),
whose arguments are passed on: with the same seed both give the same
trials. It ends when every patient has completed the DLT assessment, and
the MTD is selected from all patients.

**Second stage.** The two doses are the MTD and the dose one level
lower. New patients are enrolled one after the other, beginning with the
first arrival after the end of the first stage, until `n2` patients have
been treated at the two doses. The assignment is described in
[`bard_randomize`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md);
when both doses leave the same imbalance, each has the probability 1/2.
When the MTD is the lowest dose there is no lower dose, and the second
stage treats patients at the MTD alone, up to `n2 / 2`. The article does
not state this rule, but its sample sizes agree with it. A trial without
an MTD has no second stage. The trial ends when the last patient has
been followed for the longer of `window` and `resp_window`. When the
first stage has already treated `n2` patients at the two doses, no new
patients are enrolled and the trial ends with the DLT assessment of the
first stage.

**Selection.**
[`bard_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md)
describes the two rules. The article does not state the priors of the
DLT and the response probabilities behind the criteria of admissibility;
`prior_tox` and `prior_resp` are uniform by default.

**Prognostic factors.** The factors are independent, and a patient
responds with the probability given by a logistic model with an
intercept for every dose. The function solves the intercepts so that the
average over the patients is `p_resp`. The factors have no effect on the
DLT beyond the correlation `resp_cor` between the DLT and the response.

**Comparators.** The components of the design can be switched off one by
one. `backfill = FALSE`, `combine_stages = FALSE` and
`randomization = "simple"` together give BOIN-SR, the comparator of the
article. `combine_stages = FALSE` with the minimization gives its
benchmark, a full Pocock-Simon randomization of `n2` patients. The
version of the article whose first stage is a Bayesian logistic
regression model is not available.

To reproduce Table 4 of the article, use `target = 0.25`,
`n_cohort = 10`, `cohort_size = 3`, `window = 1`, `accrual_rate = 3`,
`n_earlystop = 9`, `stay_on_1_of_3 = TRUE`, `accrual = "uniform"` and
`no_slot = "leave"`.

## References

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless
Two-Stage Dose Optimization Design Integrating Backfill and Adaptive
Randomization. Clinical Trials, 22(4), 393-404.
[doi:10.1177/17407745251350596](https://doi.org/10.1177/17407745251350596)

Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal
Interval Design (BOIN). Clinical Cancer Research, 30(4), 673-679.

## See also

[`sim_bard_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md),
[`bard_randomize`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md),
[`bard_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md),
[`sim_bf_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md)

## Examples

``` r
# Scenario 2 of Zhao et al. (2025)
oc <- sim_bard(
  target = 0.25,
  p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
  p_resp = c(0.152, 0.181, 0.349, 0.439, 0.519),
  n_cohort = 10,
  cohort_size = 3,
  window = 1,
  accrual_rate = 3,
  n_earlystop = 9,
  stay_on_1_of_3 = TRUE,
  accrual = "uniform",
  no_slot = "leave",
  n_trials = 500,
  seed = 123
)
oc
#> BARD operating characteristics
#>   target DLT rate      : 0.25
#>   trials               : 500
#>   lambda_e / lambda_d  : 0.1968 / 0.2984
#>   Stage 1              : up to 30 patients, backfill up to 12 per dose
#>   Stage 2              : 40 patients with those of Stage 1
#>   randomization        : minimization with probability 0.95
#> 
#>                           DL1  DL2  DL3  DL4  DL5 Total / None
#> True DLT rate (%)         4.0 12.0 25.0 43.0 63.0             
#> True response rate (%)   15.2 18.1 34.9 43.9 51.9             
#> MTD selected (%)          3.2 28.6 59.6  8.4  0.2          0.0
#> OBD by response rate (%) 21.4 24.0 49.8  4.8  0.0          0.0
#> OBD by utility (%)       20.8 26.0 48.0  5.0  0.2          0.0
#> Patients treated         10.1 18.5 14.9  4.4  0.4         48.3
#> Patients in Stage 1       6.7 10.9  9.8  3.7  0.4         31.5
#> Patients backfilled       2.4  3.6  2.0  0.2  0.0          8.2
#> Patients in Stage 2       3.4  7.6  5.1  0.8  0.0         16.8
#> Patients with DLT         0.4  2.3  3.6  1.9  0.2          8.4
#> Patients with response    1.5  3.3  5.1  2.0  0.2         12.1
#> 
#> Trials that compare two doses         : 96.8%
#> Average duration (Stage 1 + Stage 2)  : 20.9 (14.3 + 6.6)
#> Imbalance of the factors (% points)   : X1* 4.2, X2* 4.2, X3 12.1
#> Difference in the numbers of patients : 0.9
```
