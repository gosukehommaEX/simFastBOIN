# Next Dose in a BF-BOIN-ET Trial

Decide the dose of the next cohort of a trial run with the backfill
BOIN-ET (BF-BOIN-ET) design of Takeda, Zhu and Hirakawa (2025), or,
while the last cohort is still under assessment, the dose for a patient
who arrives now, from the entry and event times of the patients so far.
The rules are those of
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
bf_boin_et_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  n_earlystop = 12,
  n_elimination = 6,
  suspend = 0,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.9,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability.

- target_resp:

  Numeric scalar. Lowest response probability of interest. A dose is
  excluded when its response rate is likely below it, and the backfill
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

  Numeric scalar. Length of the DLT assessment window, in the unit of
  the times.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

- n_earlystop:

  Integer scalar. Number of patients at a dose, dose escalation and
  backfill together, that closes it to backfilling, and that ends the
  trial when it is reached at the current dose and the decision would
  keep the trial there. Defaults to 12, the default of the 'bfboinet'
  package.

- n_elimination:

  Integer scalar. Number of patients a dose needs before it can be
  excluded. Defaults to 6.

- suspend:

  Numeric scalar from 0 to 1. Share of the patients at the current dose
  whose DLT assessment may still be running when the next cohort starts.
  Defaults to 0, which waits until the DLT outcomes of the cohort are
  known.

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

- cutoff_eli_resp:

  Numeric scalar. Such a dose is excluded alone when the posterior
  probability that its response rate is below `target_resp` is above
  this cutoff. Defaults to 0.90.

- psi00, psi11:

  Numeric scalars. Scores of a patient without DLT or response and of a
  patient with both, which define, with `psi_resp_no_dlt` and
  `psi_dlt_no_resp`, the utility used to choose the backfill dose and
  the OBD. Default to 40 and 60.

- psi_resp_no_dlt, psi_dlt_no_resp:

  Numeric scalars. Scores of a patient with a response and no DLT and of
  a patient with a DLT and no response. Default to 100 and 0. The
  'bfboinet' package calls them `ppsi10` and `ppsi01`.

## Value

An object of class `dose_next`, with a
[`print`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.dose_next.md)
and a
[`plot`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)
method, which is a list with components

- design:

  Name of the design.

- decision:

  `"escalate"`, `"stay"`, `"de-escalate"`, `"stop"` or `"wait"`, the
  last one while the design needs more data before it can treat the next
  cohort. For two drugs also `"move"`, for a combination that is neither
  higher nor lower, and `"new subtrial"`, and for the two-stage design
  `"second stage"`. When doses tie and the design chooses at random, the
  decisions they lead to are joined by `" or "`.

- next_dose:

  Integer vector with the dose of the next cohort: more than one dose
  when doses tie and the design chooses at random, none when the trial
  stops or waits. For two drugs an integer matrix with the columns
  `dose_a` and `dose_b`.

- tie:

  Whether doses tie.

- stop_reason:

  Why the trial stops, otherwise `NA`.

- reason:

  A sentence with the reason of the decision.

- note:

  Further remarks: when the dose of the rule is excluded, which data
  exclude a dose, and the events and patients in the data that are not
  counted; a character vector that can be empty.

- backfill:

  `NULL`, or for a design with backfilling a list with `dose`, the dose
  for a patient who arrives now (`NA` when none is open), `values`, the
  doses compared with their utilities or values, and `reason`.

- current:

  Dose of the last cohort.

- doses:

  Data frame with one row per dose: patients, patients with a pending
  assessment, events observed, the estimates behind the decision,
  whether the dose is excluded and, in `status`, one or more of
  `"current"`, `"excluded"`, `"backfill"` (the dose for a patient who
  arrives now) and `"next"` (the dose of the next cohort), or
  `"not treated"`. A dose without patients is excluded as well when a
  lower dose is excluded for its DLT data.

- rules, dims, settings:

  The boundaries, the numbers of levels of two drugs and the arguments
  of the design.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. A cohort is finished once none of
its DLT assessments is pending or, with `suspend`, once enough of the
DLT assessments at the current dose are completed. The decision is that
for the first patient of the next cohort; until then the design waits,
and the patients who arrive are backfilled. When the last patient of the
cohort has a DLT, the outcomes of the cohort can be known before the
window of that patient ends. The simulations go on backfilling until it
ends, unless every patient of the cohort has had a DLT. In that case the
function gives both the decision and, in `backfill`, the dose for a
patient who arrives before the end of the window.

Doses once excluded stay excluded, and the backfill doses are fixed at
the decision for the current cohort. The function therefore takes the
earlier decisions again, at the entry of the first patient of every
cohort. As in the simulations, the first patient backfilled after a
cohort is assigned from the rates of that decision and the others from
the rates at their arrival. The function does not know the number of
cohorts of the design: it does not end the trial at the last cohort, and
it does not choose the backfill dose for the `backfill_extension` of the
simulations.

As in
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
one DLT in 3 patients at the current dose always leads to a stay, even
when 1 / 3 is above the de-escalation boundary that is shown. The
probabilities of the exclusion rules count the patients still under
assessment as patients without the event, so that a dose can be excluded
early for its response data. When no higher dose is admissible the next
cohort stays at the current dose, even if the response data exclude it;
if the DLT data exclude it, the next cohort goes to the highest
admissible dose below it. Doses are excluded at the decisions only:
while the design waits, a remark tells when the data observed so far
would exclude a dose for its DLTs.

The backfill doses follow from the last decision, not from the dose that
was given after it. When the last cohort was treated at a lower dose
than the design had called for, they can include that dose and higher
ones.

## References

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. Pharmaceutical Statistics, 24, e2470.
[doi:10.1002/pst.2470](https://doi.org/10.1002/pst.2470)

## See also

[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Two cohorts; days since the start of the trial, windows of 30 days
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 50, 60, 70),
  tox_time  = c(NA, NA, NA, NA, 75, NA),
  resp_time = c(NA, 30, NA, 65, 80, NA)
)

# Day 80: the second cohort is still under assessment, and a patient who
# arrives now is backfilled
bf_boin_et_next(target = 0.30, target_resp = 0.25, patients = patients,
                time = 80, n_doses = 5, window = 30)
#> BF-BOIN-ET design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   response rate   : backfill from the lowest dose with at least 0.197
#>   time            : 80
#> 
#> Decision: wait before treating the next cohort
#>   1 of the 3 patients of the last cohort at dose 2 is still under assessment
#>   for DLTs.
#> 
#> Backfill: a patient who arrives now is treated at dose 1
#>   Dose 1 is the only dose open for backfilling.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate  Value      Status
#>     1        3       0    0     1    0.000      0.333 60.000    backfill
#>     2        3       1    1     2    0.429      0.857      -     current
#>     3        0       0    0     0        -          -      - not treated
#>     4        0       0    0     0        -          -      - not treated
#>     5        0       0    0     0        -          -      - not treated

# Day 101: the dose of the third cohort
x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
                     patients = patients, time = 101, n_doses = 5,
                     window = 30)
x
#> BF-BOIN-ET design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   response rate   : backfill from the lowest dose with at least 0.197
#>   time            : 101
#> 
#> Decision: stay at dose 2
#>   One of the three patients at dose 2 had a DLT: the rule calls for a stay.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate        Status
#>     1        3       0    0     1    0.000      0.333       treated
#>     2        3       0    1     2    0.333      0.667 current, next
#>     3        0       0    0     0        -          -   not treated
#>     4        0       0    0     0        -          -   not treated
#>     5        0       0    0     0        -          -   not treated
x$next_dose
#> [1] 2
```
