# Next Dose in a BF-BOIN Trial

Decide the dose of the next cohort of a trial run with the BOIN design
with backfilling (BF-BOIN) of Zhao et al. (2024), or, while the last
cohort is still under assessment, the dose for a patient who arrives
now, from the entry and event times of the patients so far. The rules
are those of
[`sim_bf_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
bf_boin_next(
  target,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  n_cap = 12,
  backfill_dose = c("highest", "lowest"),
  conflict_dose = c("highest", "lowest"),
  n_earlystop = 18,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  extrasafe = FALSE,
  offset = 0.05,
  stay_on_1_of_3 = FALSE,
  n_earlystop_rule = c("with_stay", "simple")
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.25.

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

  Numeric scalar. Length of the window within which a response is
  observed. Defaults to `window`.

- n_cap:

  Integer scalar. A dose is no longer backfilled once this many
  patients, from the dose escalation and from backfilling together, have
  been treated at it. The dose escalation can still treat patients at
  the dose. Defaults to 12.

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

- n_earlystop_rule:

  Character scalar, either `"with_stay"` or `"simple"`. See
  [`boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md).

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md).
The estimates are the DLT rates among the patients who have completed
the assessment. `n_pending` counts the patients under assessment for
DLTs.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. The dose of the next cohort is given
once every patient of the last cohort has completed the DLT assessment.
Until then a patient who arrives is backfilled, unless the data at a
lower dose eliminate it; when the lowest dose is eliminated, the trial
stops without waiting for the cohort. Doses once eliminated stay
eliminated, so the function applies the elimination rule at the entry of
every earlier patient, as the simulations do. A patient who arrived and
was not enrolled is not in the data, so a dose that was eliminated at
such an arrival only is not taken as eliminated later. The maximum
numbers of cohorts and of patients are not checked.

Without a backfilled patient at a lower dose the decision is that of
[`boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md).
The BARD design of Zhao et al. (2025),
[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md),
runs its dose escalation with these rules, too; its second stage has
[`bard_randomize`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md)
and
[`bard_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md).

## References

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless
Two-Stage Dose Optimization Design Integrating Backfill and Adaptive
Randomization. Clinical Trials, 22(4), 393-404.
[doi:10.1177/17407745251350596](https://doi.org/10.1177/17407745251350596)

Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal
Interval Design (BOIN). Clinical Cancer Research, 30(4), 673-679.

## See also

[`sim_bf_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Two cohorts and one backfilled patient; windows of 30 days
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2, 1),
  cohort    = c(1, 1, 1, 2, 2, 2, NA),
  enter     = c(0, 10, 20, 50, 60, 70, 80),
  tox_time  = c(NA, NA, NA, NA, 75, NA, NA),
  resp_time = c(NA, 30, NA, 65, 80, NA, 95)
)

# Day 90: a patient who arrives now is backfilled
bf_boin_next(target = 0.25, patients = patients, time = 90, n_doses = 5,
             window = 30)
#> BF-BOIN design: dose for the next cohort
#>   target DLT rate : 0.25
#>   DLT rate        : escalate at most 0.197, de-escalate above 0.298
#>   time            : 90
#> 
#> Decision: wait before treating the next cohort
#>   1 of the 3 patients of the last cohort at dose 2 is still under assessment
#>   for DLTs.
#>   Not counted: 1 response after 'time'.
#> 
#> Backfill: a patient who arrives now is treated at dose 1
#>   Dose 1 is the highest dose below the current one that is open: a response
#>   has been observed at it or at a lower dose, it has fewer patients than
#>   'n_cap' and its data do not close it.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate      Status
#>     1        4       1    0     1    0.000    backfill
#>     2        3       1    1     2    0.500     current
#>     3        0       0    0     0        - not treated
#>     4        0       0    0     0        - not treated
#>     5        0       0    0     0        - not treated

# Day 101: the dose of the third cohort
bf_boin_next(target = 0.25, patients = patients, time = 101, n_doses = 5,
             window = 30)
#> BF-BOIN design: dose for the next cohort
#>   target DLT rate : 0.25
#>   DLT rate        : escalate at most 0.197, de-escalate above 0.298
#>   time            : 101
#> 
#> Decision: de-escalate to dose 1
#>   The DLT rate at dose 2 is 0.333, above lambda_d = 0.298: the rule calls for
#>   a de-escalation.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate      Status
#>     1        4       1    0     2    0.000        next
#>     2        3       0    1     2    0.333     current
#>     3        0       0    0     0        - not treated
#>     4        0       0    0     0        - not treated
#>     5        0       0    0     0        - not treated
```
