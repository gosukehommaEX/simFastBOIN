# Next Dose in a BE-BOIN Trial

Decide the dose of the next cohort of a trial run with the BE-BOIN
design of Chen et al. (2026), which allows for backfilling and for
late-onset toxicity, or, while the design waits, the dose for a patient
who arrives now, from the entry and event times of the patients so far.
The rules are those of
[`sim_be_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
be_boin_next(
  target,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  n_cap = 12,
  backfill_dose = c("highest", "lowest"),
  conflict_dose = c("lowest", "highest"),
  max_pending_ratio = 0.49,
  min_completed = 0,
  min_follow_up = 0.25,
  n_earlystop = 18,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  extrasafe = FALSE,
  offset = 0.05,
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
  estimate: `"lowest"` (the default here, following Chen et al., 2026)
  or `"highest"` (the default of
  [`bf_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_simulate.md),
  following Zhao et al., 2024).

- max_pending_ratio:

  Numeric scalar greater than 0 and at most 1. Rule 1 of the design: the
  escalation is suspended when the proportion of pending patients at the
  current dose exceeds this value, unless the dose is de-escalated
  whatever their outcomes. Defaults to 0.49, which suspends when fewer
  than 51 percent have completed the assessment, as in Chen et al.
  (2026). See
  [`tite_boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md).

- min_completed:

  Integer scalar. While some patients are pending, escalation requires
  at least this many patients with a completed assessment. Defaults to
  0, which the design does not use. See
  [`tite_boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md).

- min_follow_up:

  Numeric scalar between 0 and 1. Rule 2 of the design: escalation
  requires every pending patient at the current dose to have been
  followed for at least this fraction of the window. Defaults to 0.25,
  as in Chen et al. (2026). See
  [`tite_boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md).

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

- n_earlystop_rule:

  Character scalar, either `"with_stay"` or `"simple"`. See
  [`boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md).

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md).
The estimates are the DLT rates with the pending patients imputed.
`n_pending` counts the patients under assessment for DLTs.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. The dose of the next cohort is given
as soon as the rules of TITE-BOIN allow a decision. Until then a patient
who arrives is backfilled. Doses once eliminated stay eliminated, so the
function applies the elimination rule at the entry of every earlier
patient, as the simulations do. A patient who arrived and was not
enrolled is not in the data, so a dose that was eliminated at such an
arrival only is not taken as eliminated later. The maximum numbers of
cohorts and of patients are not checked.

Without a backfilled patient at a lower dose the decision is that of
[`tite_boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md)
with `method = "imputation"`.

Chen et al. (2026) allow a patient to be backfilled at a dose with at
most \\n\_{cap}\\ patients. The function asks for fewer than `n_cap`
patients, the rule of Zhao et al. (2024), so that a dose does not take
more than `n_cap` patients by backfilling.

## References

Chen, K., Zhao, Y., Takeda, K. and Yuan, Y. (2026). BE-BOIN: A Dose
Optimization Design Accommodating Backfill and Late-Onset Toxicity.
Therapeutic Innovation and Regulatory Science, 60(6), 1848-1860.
[doi:10.1007/s43441-026-00994-0](https://doi.org/10.1007/s43441-026-00994-0)

## See also

[`sim_be_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Two cohorts and one backfilled patient; windows of 90 days
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2, 1),
  cohort    = c(1, 1, 1, 2, 2, 2, NA),
  enter     = c(0, 10, 20, 90, 100, 110, 125),
  tox_time  = c(NA, NA, NA, NA, 150, NA, NA),
  resp_time = c(NA, 50, NA, 140, NA, NA, 160)
)

# Day 130: too many patients are pending
be_boin_next(target = 0.25, patients = patients, time = 130, n_doses = 5,
             window = 90)
#> BE-BOIN design: dose for the next cohort
#>   target DLT rate : 0.25
#>   DLT rate        : escalate at most 0.197, de-escalate above 0.298
#>   time            : 130
#> 
#> Decision: wait before treating the next cohort
#>   3 of the 3 patients at dose 2 are still under assessment, and the rules of
#>   'max_pending_ratio', 'min_completed' and 'min_follow_up' ask for more
#>   follow-up before the next cohort.
#>   Not counted: 1 DLT after 'time', 2 responses after 'time'.
#> 
#> Backfill: a patient who arrives now is treated at dose 1
#>   Dose 1 is the highest dose below the current one that is open: a response
#>   has been observed at it or at a lower dose, it has fewer patients than
#>   'n_cap' and its data do not close it.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate      Status
#>     1        4       1    0     1    0.008    backfill
#>     2        3       3    0     0    0.095     current
#>     3        0       0    0     0        - not treated
#>     4        0       0    0     0        - not treated
#>     5        0       0    0     0        - not treated

# Day 192: the dose of the third cohort, with one patient pending
be_boin_next(target = 0.25, patients = patients, time = 192, n_doses = 5,
             window = 90)
#> BE-BOIN design: dose for the next cohort
#>   target DLT rate : 0.25
#>   DLT rate        : escalate at most 0.197, de-escalate above 0.298
#>   time            : 192
#> 
#> Decision: de-escalate to dose 1
#>   The DLT rate at dose 2 is 0.351, above lambda_d = 0.298: the rule calls for
#>   a de-escalation.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate      Status
#>     1        4       1    0     2    0.002        next
#>     2        3       1    1     1    0.351     current
#>     3        0       0    0     0        - not treated
#>     4        0       0    0     0        - not treated
#>     5        0       0    0     0        - not treated
```
