# Next Dose in a TITE-BOIN12 Trial

Decide the dose of the next cohort of a trial run with the time-to-event
BOIN12 (TITE-BOIN12) design of Zhou et al. (2022) from the entry and
event times of the patients so far. The rules are those of
[`sim_tite_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
tite_boin12_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  min_completed_share = 0.5,
  pending_estimate = c("conditional", "marginal"),
  n_earlystop = NULL,
  n_earlystop_rule = c("with_stay", "simple"),
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.9,
  psi00 = 40,
  psi11 = 60,
  benchmark_weight = 0.5,
  utility_prior = c(1, 1),
  n_star = 6,
  n_explore = 9,
  tie_break = c("higher", "random"),
  no_candidate = c("nearest", "stop"),
  explore_from = c("any", "admissible")
)
```

## Arguments

- target:

  Numeric scalar. Highest acceptable DLT probability, called phi_T by
  Lin et al. (2020). It is the target of the BOIN boundaries `lambda_e`
  and `lambda_d`, of the admissibility of a dose and of the MTD that
  bounds the OBD. Lin et al. recommend a value slightly above the target
  of a design that only considers toxicity, for example 0.35 instead of
  0.30.

- target_resp:

  Numeric scalar. Lowest acceptable response probability, phi_E. Note
  that this is a lower limit, as in
  [`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
  whereas the `target_resp` of
  [`sim_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md)
  is a target.

- patients:

  Data frame with one row per patient and the columns

  `dose`

  :   Dose level of the patient, from 1.

  `cohort`

  :   Number of the cohort, 1, 2, ..., in the order of entry.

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

- min_completed_share:

  Numeric scalar from 0 to 1. Share of the patients at the current dose
  who must have finished both assessments before the next decision; the
  decision, and the accrual, wait until then. Defaults to 0.5, the rule
  of Zhou et al. (2022), who suspend the accrual when more than half of
  the patients at the current dose have a pending outcome. With 1 every
  decision waits for all the outcomes, as in BOIN12.

- pending_estimate:

  Character scalar. Value that replaces a pending outcome Y in the
  quasi-binomial likelihood: `"conditional"` (the default), the
  probability of the event given that it has not occurred during the
  time followed, `pi_hat * (1 - w) / (1 - pi_hat * w)`, with `w` the
  fraction of the window followed, as in Equation (11) of Zhou et al.
  (2022); or `"marginal"`, the estimate `pi_hat` itself, which
  reproduces the desirabilities of Table S.3 of their Supplement. See
  Details.

- n_earlystop:

  Integer scalar or `NULL`. The trial stops once the current dose has
  this many patients and, with `n_earlystop_rule = "with_stay"`, the
  decision is to stay there. Defaults to `NULL`, no early stopping. Use
  the value of the simulations that support the protocol.

- n_earlystop_rule:

  Character scalar. `"with_stay"` (the default) ends the trial at
  `n_earlystop` only when the next cohort would stay at the current
  dose, as in the example of Zhou et al. (2022); `"simple"` ends it in
  any case.

- p_saf, p_tox:

  Numeric scalars or `NULL`. Highest DLT probability deemed
  subtherapeutic and lowest deemed overly toxic, which give the BOIN
  boundaries. Default to `0.6 * target` and `1.4 * target`.

- cutoff_eli:

  Numeric scalar. A dose is inadmissible, together with every higher
  dose, when the posterior probability that its DLT rate exceeds
  `target` is at least this cutoff. Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A dose is inadmissible when the posterior probability
  that its response rate is below `target_resp` is at least this cutoff.
  Defaults to 0.90.

- psi00, psi11:

  Numeric scalars from 0 to 100. Utility of a patient without DLT and
  without response, and with both. The utility of a response without DLT
  is 100 and that of a DLT without response is 0. Default to 40 and 60,
  the example of Lin et al. (2020).

- benchmark_weight:

  Numeric scalar above 0 and at most 1. The utility benchmark is
  `benchmark_weight * u_low + (1 - benchmark_weight) * 100`, where
  `u_low` is the expected utility of a dose whose DLT and response
  probabilities are `target` and `target_resp`, the two outcomes being
  independent. Defaults to 0.5, the benchmark of Lin et al. (2020); Lu
  et al. (2025) use 0.6.

- utility_prior:

  Numeric vector of two positive numbers. Beta prior of the utility of a
  dose divided by 100. Defaults to `c(1, 1)`.

- n_star:

  Integer scalar. With at least this many patients at the current dose
  and a DLT rate between `lambda_e` and `lambda_d`, the next dose is
  chosen from the current dose and the dose below. Defaults to 6.

- n_explore:

  Integer scalar. With at least this many patients at the current dose,
  a DLT rate below `lambda_d` and an untried admissible dose above, the
  next cohort goes to that dose. Defaults to 9.

- tie_break:

  Character scalar. Choice among the doses of equal desirability:
  `"higher"` (the default) takes the highest of them, the rule of the
  BOIN12 software according to the 'escalation' package; `"random"`
  takes one of them at random, as stated in Table S2 of the Supplement
  of Lin et al. (2020). See Details.

- no_candidate:

  Character scalar. What happens when none of the doses allowed for the
  next cohort is admissible: `"nearest"` (the default) goes to the
  admissible dose nearest to the current one; `"stop"` ends the trial
  without an OBD. See Details.

- explore_from:

  Character scalar. Doses from which the exploration rule (see
  `n_explore`) escalates: `"any"` (the default) from any dose, as in the
  'escalation' package; `"admissible"` only from an admissible dose, as
  the results published by Lin et al. (2020) indicate. See Details.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. `doses` holds the DLT and response rates in
which a pending patient counts by the fraction of the window followed,
and the desirability of every dose, the posterior probability that its
mean utility exceeds the benchmark.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. The decision needs a share
`min_completed_share` of the patients at the current dose who have
finished both assessments; until then the design waits. With
`tie_break = "random"` the function returns all tied doses in
`next_dose`. The maximum number of cohorts is not checked.

When neither the current dose nor a dose allowed for the next cohort is
admissible, `no_candidate = "nearest"` gives the nearest admissible
dose, which can be a higher one even though the DLT rate calls for a
de-escalation; a remark then says so, and `no_candidate = "stop"` ends
the trial instead.

With every assessment completed the desirabilities are those of
[`boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md).

## References

Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
(2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
optimal biological dose with late-onset toxicity and efficacy.
Statistics in Medicine, 41(11), 1918-1931.
[doi:10.1002/sim.9337](https://doi.org/10.1002/sim.9337)

## See also

[`sim_tite_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12.md),
[`boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Two cohorts; windows of 30 days for DLTs and 60 days for responses
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 70, 80, 90),
  tox_time  = c(NA, NA, NA, NA, 85, NA),
  resp_time = c(NA, 30, NA, 95, 100, NA)
)
x <- tite_boin12_next(target = 0.35, target_resp = 0.25,
                      patients = patients, time = 131, n_doses = 5,
                      window = 30, resp_window = 60)
x
#> TITE-BOIN12 design: dose for the next cohort
#>   target DLT rate      : 0.35
#>   lowest response rate : 0.25
#>   DLT rate             : low at most 0.276, high at least 0.419
#>   time                 : 131
#> 
#> Decision: stay at dose 2
#>   The DLT rate at dose 2 is 0.333, between lambda_e = 0.276 and lambda_d =
#>   0.419: of doses 1, 2 and 3, the admissible one with the highest
#>   desirability is next.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate Desirability        Status
#>     1        3       0    0     1    0.000      0.333        0.269       treated
#>     2        3       1    1     2    0.333      0.745        0.454 current, next
#>     3        0       0    0     0        -          -        0.295   not treated
#>     4        0       0    0     0        -          -        0.295   not treated
#>     5        0       0    0     0        -          -        0.295   not treated
x$next_dose
#> [1] 2
```
