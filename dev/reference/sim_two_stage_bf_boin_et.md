# Operating Characteristics of the Two-Stage BF-BOIN-ET Design

Simulate trials of the seamless two-stage phase I/II design with
backfill and joint monitoring of Takeda et al. (2026) under one scenario
of DLT and response probabilities. Stage 1 finds two candidate doses
with the dose escalation and backfilling of BF-BOIN-ET. Stage 2 treats
more patients at these doses, stops them for futility or for efficacy,
and selects the optimal biological dose (OBD), which the article calls
the optimal dose.

## Usage

``` r
sim_two_stage_bf_boin_et(
  target,
  target_resp,
  p_true,
  p_resp,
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

- p_true:

  Numeric vector. True DLT probability at each dose level, in increasing
  dose order.

- p_resp:

  Numeric vector of the same length as `p_true`. True response
  probability at each dose level.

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

An object of class `two_stage_bf_boin_et_oc`, which is a list with
components

- design:

  `"Two-stage BF-BOIN-ET"`.

- target, target_resp, p_true, p_resp:

  The targets and the scenario.

- n_doses, n_trials:

  Numbers of doses and of simulated trials.

- lambda1, lambda2, eta1:

  The escalation and de-escalation boundaries of the DLT rate and the
  boundary of the response rate in Stage 1.

- boundary:

  Data frame of the stopping boundaries of Stage 2.

- sel_percent:

  Percentage of trials selecting each dose as the OBD.

- claim_percent:

  Percentage of trials selecting each dose as the OBD and claiming its
  efficacy.

- percent_no_obd:

  Percentage of trials selecting no OBD.

- candidate_percent:

  Percentage of trials taking each dose to Stage 2.

- n_pts_dose:

  Average number of patients treated at each dose in both stages.

- n_stage1_dose, n_bf_dose, n_stage2_dose:

  Average numbers of patients treated in Stage 1, of backfilled patients
  among them, and of patients treated in Stage 2 at each dose.

- n_tox_dose, n_resp_dose:

  Average numbers of DLTs and responses at each dose in both stages.

- total_n_pts, total_n_stage1, total_n_bf, total_n_stage2, total_n_tox,
  total_n_resp:

  Their averages per trial.

- duration, duration_stage1, duration_stage2:

  Average durations of the trial and of its stages. A stage ends when
  the last of its patients has finished both assessments.

- stop_reason_percent:

  Percentage of trials ending the escalation for each reason, see
  Details.

- outcome_percent:

  Percentage of trials with each outcome of Stage 2, see Details.

- settings:

  List of the design parameters.

- call:

  The matched call.

- trials:

  When `keep_trials` is `TRUE`, a list with the matrices `n_stage1`,
  `n_bf`, `n_stage2`, `n_tox_stage1`, `n_resp_stage1`, `n_tox`,
  `n_resp`, `candidate`, `futility_look` and `efficacy_look` (one row
  per trial; the last two hold the look at which a dose crossed the
  boundary, or 0), and the vectors `stop_reason`, `outcome`,
  `looks_used`, `mtd_stage1`, `obd` (`NA` when none), `claim`,
  `duration_stage1` and `duration`.

## Details

**Stage 1.** A cohort is treated at the current dose. The next cohort
starts with the first patient who arrives once the DLT window of its
last patient has ended or all its patients have had a DLT. The patients
who arrive in between are backfilled one by one, when the current dose
is not the lowest, to a backfill dose with fewer than `n_earlystop`
patients. The rates count a patient still under assessment by the
fraction of the window followed. The trial escalates when the DLT rate
at the current dose is at most `lambda1`, de-escalates when it is above
`lambda2` (except after 1 DLT in 3 patients) and stays otherwise. The
backfill doses are those from the lowest dose whose response rate is at
least `eta1` up to the current dose (escalation), the dose below it
(stay) or two doses below it (de-escalation). A dose with
`n_elimination` patients is excluded for good, together with every
higher dose, when the posterior probability of a DLT rate above `target`
exceeds `cutoff_eli`, where the patients still under assessment count as
patients without a DLT.

The escalation ends for one of these reasons (`stop_reason`):
`"no_admissible_dose"` when every dose is excluded, which also ends the
trial, `"n_escalation"` when the maximum number of patients has been
treated in the escalation cohorts, or `"n_earlystop"` when the dose of
the next cohort already has `n_earlystop` patients.

**Stage 2.** Once all outcomes of Stage 1 are known, the MTD is
estimated as in BOIN, and the dose below it with the highest utility
(ties to the higher dose) is the second candidate. Before each look
patients are randomized to the candidate doses until every one has the
number of patients of the look, both stages together. When all outcomes
are known, a dose that crosses a futility boundary takes no more
patients. The trial ends when all have done so, without an OBD, or when
a dose crosses the efficacy boundary and has a higher utility than the
other doses still studied; this dose is the OBD. Otherwise the OBD is
the candidate dose with the highest utility at the last look (ties to
the lower dose), even if it crossed no efficacy boundary or was stopped
for futility earlier, and `claim_percent` tells how often its efficacy
was claimed. The outcomes of Stage 2 are `"no_stage2"`, `"futility"`,
`"efficacy"` and `"completed"`.

**Differences from the article.** The rules above follow Section 2.1.3
of the article, except for these four, which are those of version 1.1.0
of the 'bfboinet' package:

- One DLT in 3 patients never leads to a de-escalation. In the article
  every DLT rate above `lambda2` does. The two rules differ for a
  `target` of about 0.28 and below, where 1 / 3 is above `lambda2`.

- When the dose with the highest utility has `n_earlystop` patients, the
  patients are backfilled to the open dose with the next highest
  utility. In the article the backfilling stops.

- The escalation ends as soon as the dose of the next cohort has
  `n_earlystop` patients. In the article it ends when the current dose
  has them and is recommended again, and nothing is said about a return
  to another dose with that many patients.

- The article does not say how the patients still under assessment count
  when a dose is excluded.

**Differences from the 'bfboinet' package.** With
`bfboinet_compatible = TRUE` the trials follow
[`bfboinet::get.oc.backboinet_rp2()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet_rp2.html)
in these points as well:

- The candidate doses are chosen with the outcomes known at the last
  decision of Stage 1, although the trial waits for the others.

- For the second candidate, the DLT rates behind the utilities are made
  monotone over the doses below the MTD only, without the rate of the
  MTD, and a dose with fewer than `n_elimination` patients is left out
  as well when its DLT data meet the exclusion rule.

- With `backfill = "equal"` and only one dose \\j\\ left to choose, the
  dose is drawn from 1, ..., \\j\\, because of the behavior of
  [`sample`](https://rdrr.io/r/base/sample.html) with a single number.

- At the looks before the last one, the DLT rates behind the utilities
  are made monotone over all doses, with a rate of 0 at the doses never
  tried, which can lower the rates of the candidate doses.

- A dose may stop the trial for efficacy when its utility equals that of
  the other dose.

- The first patient backfilled after each decision is assigned by the
  rates at that decision.

- The candidate doses are filled one after the other, the first patient
  of the second dose arriving with the last of the first dose.

- The escalation ends only when the escalation cohorts have exactly
  `n_escalation` patients. It also ends when the trial would escalate
  from an excluded highest dose (`"top_dose_excluded"`), and an
  escalation from another excluded dose stays there.

In both cases the utilities are compared after rounding to ten decimals,
as in
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md).

## References

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
two-stage phase I/II trial design with backfill and joint monitoring for
dose optimization. Pharmaceutical Statistics, 25, e70092.
[doi:10.1002/pst.70092](https://doi.org/10.1002/pst.70092)

## See also

[`two_stage_bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md),
[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md),
[`sim_two_stage_bf_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et_multi.md),
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)

## Examples

``` r
# Scenario 4 of Takeda et al. (2026), with looks at 18 to 36 patients
boundary <- two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
  looks = c(18, 24, 30, 36)
)
oc <- sim_two_stage_bf_boin_et(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
  p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
  boundary = boundary, window = 1, accrual_rate = 3,
  n_trials = 300, seed = 123
)
oc
#> Two-stage BF-BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 300
#>   Stage 1              : 36 patients in cohorts of 3, 12 per dose with backfill
#>   backfill dose        : highest utility
#>   Stage 2              : 2 doses, looks at 18/24/30/36 patients
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>                                DL1  DL2  DL3  DL4  DL5 Total / No OBD
#> True DLT rate (%)              3.0  6.0 10.0 30.0 45.0               
#> True response rate (%)        10.0 20.0 40.0 45.0 50.0               
#> OBD selected (%)               0.0  6.3 58.3 26.7  2.7            6.0
#> OBD with efficacy claimed (%)  0.0  3.3 57.7 25.3  2.3               
#> Patients treated               5.6 10.3 18.6 17.7  5.4           57.6
#> Patients in Stage 1            4.7  6.7 10.7 10.2  4.1           36.4
#> Patients backfilled            1.3  3.0  5.1  1.6  0.1           11.1
#> Patients in Stage 2            0.9  3.7  7.9  7.6  1.2           21.3
#> Patients with DLT              0.2  0.5  1.9  5.4  2.6           10.5
#> Patients with response         0.5  2.0  7.4  8.1  2.6           20.7
#> 
#> Trials without Stage 2                : 0%
#> Trials stopped for futility           : 6%
#> Trials stopped for efficacy           : 85%
#> Average duration (Stage 1 + Stage 2)  : 24 (15.9 + 8.2)
```
