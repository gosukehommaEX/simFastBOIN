# Next Dose in a Trial of the Two-Stage Design with Backfill

Decide the dose of the next cohort in Stage 1 of a trial run with the
seamless two-stage design with backfill of Takeda et al. (2026), or,
while the last cohort is still under assessment, the dose for a patient
who arrives now, from the entry and event times of the patients so far.
Once the escalation has ended, the function gives the doses of Stage 2.
The rules are those of
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
two_stage_bf_boin_et_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  n_escalation = 36,
  cohort_size = 3,
  n_earlystop = 12,
  n_elimination = 6,
  backfill = c("utility", "equal"),
  n_candidates = 2,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  cutoff_eli = 0.95,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0,
  escalation_ended = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability.

- target_resp:

  Numeric scalar. Minimum response probability required. The backfill
  doses start from the lowest dose whose response rate reaches the
  boundary `eta1` derived from it.

- patients:

  Data frame with one row per patient and the columns

  `dose`

  :   Dose level of the patient, from 1.

  `cohort`

  :   Number of the dose-escalation cohort, 1, 2, ..., in the order of
      entry; `NA` for a backfilled patient.

  `enter`

  :   Time of entry.

  `tox_time`

  :   Time at which the patient had a DLT, on the same clock as `enter`;
      `NA` without a DLT.

  `resp_time`

  :   The same for the response.

  Events after `time` or outside the assessment window are not counted,
  and patients who enter after `time` are left out, so that a past
  decision can be looked up in the data of a later one.

- time:

  Numeric scalar. The time of the decision, on the clock of `patients`.

- n_doses:

  Integer scalar. Number of doses of the trial.

- window:

  Numeric scalar. Length of the DLT assessment window.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

- n_escalation:

  Integer scalar. Maximum number of patients in the escalation cohorts
  of Stage 1. Defaults to 36.

- cohort_size:

  Integer scalar. Number of patients in an escalation cohort. Defaults
  to 3. A cohort is smaller when fewer patients are missing to
  `n_earlystop` at the dose or to `n_escalation`.

- n_earlystop:

  Integer scalar. Maximum number of patients at a dose in Stage 1, dose
  escalation and backfill together. It must be below the number of
  patients at the first look of `boundary`. Defaults to 12.

- n_elimination:

  Integer scalar. Number of patients a dose needs before it can be
  excluded in Stage 1. Defaults to 6.

- backfill:

  Character string. Rule for the backfill dose: `"utility"` for the open
  dose with the highest utility or `"equal"` for one of the open doses
  drawn with equal probability.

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

- escalation_ended:

  Logical scalar. `TRUE` once the function has ended the escalation, to
  choose the doses of Stage 2 from the outcomes of all patients of
  Stage 1. Defaults to `FALSE`.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md).
When the escalation ends, `decision` is `"stop"` and `stop_reason` is
`"n_escalation"`, `"n_earlystop"` or `"no_admissible_dose"`; only the
last one ends the trial. With `escalation_ended = TRUE`, `decision` is
`"second stage"` and `next_dose` holds the doses of Stage 2, the highest
of them being the estimated MTD.

## Details

Stage 1 differs from the BF-BOIN-ET design of
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md)
in three points: only DLT data exclude a dose, the escalation ends as
soon as the dose of the next cohort has `n_earlystop` patients, and
every backfilled patient is assigned from the rates at the time of
arrival. A cohort is smaller than `cohort_size` when fewer patients are
left before `n_earlystop` is reached at its dose or `n_escalation` in
the trial; a remark then tells how many can be treated.

As in
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md),
one DLT in 3 patients at the current dose always leads to a stay, even
when 1 / 3 is above the de-escalation boundary that is shown. The
backfill doses follow from the last decision, not from the dose that was
given after it: when the last cohort was treated at a lower dose than
the design had called for, they can include that dose and higher ones.

With `backfill = "equal"` the dose of a backfilled patient is drawn with
the random number generator of R when several doses are open: call
[`set.seed`](https://rdrr.io/r/base/Random.html) first to document an
assignment. The function does not choose the backfill dose for the
`backfill_extension` of the simulations, and it does not follow
`bfboinet_compatible = TRUE`.

In Stage 2 the patients are randomized to the doses given here, and the
boundaries of
[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md)
decide at every look.

## References

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
two-stage phase I/II trial design with backfill and joint monitoring for
dose optimization. Pharmaceutical Statistics, 25, e70092.
[doi:10.1002/pst.70092](https://doi.org/10.1002/pst.70092)

## See also

[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md),
[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Three cohorts and two backfilled patients; days since the start of the
# trial, windows of 30 days, an escalation of at most nine patients
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2, 1, 3, 3, 3, 2),
  cohort    = c(1, 1, 1, 2, 2, 2, NA, 3, 3, 3, NA),
  enter     = c(0, 10, 20, 50, 60, 70, 80, 101, 110, 120, 125),
  tox_time  = c(NA, NA, NA, NA, NA, NA, NA, NA, 118, NA, NA),
  resp_time = c(NA, 30, NA, 65, 80, NA, NA, 115, 125, NA, 140)
)

# Day 124: a patient who arrives now is backfilled
two_stage_bf_boin_et_next(target = 0.30, target_resp = 0.25,
                          patients = patients, time = 124, n_doses = 5,
                          window = 30, n_escalation = 9)
#> Two-stage BF-BOIN-ET design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   response rate   : backfill from the lowest dose with at least 0.197
#>   time            : 124
#> 
#> Decision: wait before treating the next cohort
#>   2 of the 3 patients of the last cohort at dose 3 are still under assessment
#>   for DLTs.
#>   Not counted: 1 patient who entered after 'time', 1 response after 'time'.
#> 
#> Backfill: a patient who arrives now is treated at dose 2
#>   Of doses 1 and 2, which are open for backfilling, dose 2 has the highest
#>   utility.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate  Value      Status
#>     1        4       0    0     1    0.000      0.250 55.000     treated
#>     2        3       0    0     2    0.000      0.667 80.000    backfill
#>     3        3       3    1     1    0.526      0.625      -     current
#>     4        0       0    0     0        -          -      - not treated
#>     5        0       0    0     0        -          -      - not treated

# Day 151: the escalation ends, and day 160: the doses of Stage 2
two_stage_bf_boin_et_next(target = 0.30, target_resp = 0.25,
                          patients = patients, time = 151, n_doses = 5,
                          window = 30, n_escalation = 9)$stop_reason
#> [1] "n_escalation"
two_stage_bf_boin_et_next(target = 0.30, target_resp = 0.25,
                          patients = patients, time = 160, n_doses = 5,
                          window = 30, n_escalation = 9,
                          escalation_ended = TRUE)
#> Two-stage BF-BOIN-ET design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   response rate   : backfill from the lowest dose with at least 0.197
#>   time            : 160
#> 
#> Decision: start the second stage at doses 2 and 3
#>   Dose 3 is the estimated MTD, and dose 2 has the highest utility among the
#>   lower doses.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate        Status
#>     1        4       0    0     1    0.000      0.250       treated
#>     2        4       0    0     3    0.000      0.750          next
#>     3        3       0    1     2    0.333      0.667 current, next
#>     4        0       0    0     0        -          -   not treated
#>     5        0       0    0     0        -          -   not treated
```
