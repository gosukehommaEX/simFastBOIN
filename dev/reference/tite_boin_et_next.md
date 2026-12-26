# Next Dose in a TITE-BOIN-ET Trial

Decide the dose of the next cohort of a trial run with the time-to-event
BOIN-ET (TITE-BOIN-ET) design of Takeda, Morita and Taguri (2020) from
the entry and event times of the patients so far. The rules are those of
[`sim_tite_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
tite_boin_et_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  min_completed_share = 0.5,
  n_earlystop = NULL,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.99,
  p_eli = NULL,
  p_eli_resp = NULL,
  boinet_compatible = FALSE,
  prior = rep(1/6, 6)
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.30.

- target_resp:

  Numeric scalar. Target response probability, for example 0.60.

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
  decision waits until then. Defaults to 0.5, the rule of the 'boinet'
  package. Takeda et al. (2020) did not wait in their simulations, which
  is `min_completed_share = 0`, and recommended such a rule when the
  accrual is fast.

- n_earlystop:

  Integer scalar or `NULL`. The trial stops once a dose has this many
  patients. Defaults to `NULL`, no early stopping. Use the value of the
  simulations that support the protocol.

- p_saf:

  Numeric scalar. Highest DLT probability deemed subtherapeutic.
  Defaults to `0.1 * target`, the value recommended by Takeda et al.
  (2018), which is far below the `0.6 * target` of the BOIN design.

- p_tox:

  Numeric scalar. Lowest DLT probability deemed overly toxic. Defaults
  to `1.4 * target`.

- p_saf_resp:

  Numeric scalar. Highest response probability deemed subtherapeutic.
  Defaults to `0.6 * target_resp`.

- cutoff_eli:

  Numeric scalar. A dose is no longer admissible when the posterior
  probability that its DLT rate is below `p_eli` falls below
  `1 - cutoff_eli`. Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A dose is no longer admissible when the posterior
  probability that its response rate is above `p_eli_resp` falls below
  `1 - cutoff_eli_resp`. Defaults to 0.99.

- p_eli:

  Numeric scalar or `NULL`. DLT probability of the rule above. Defaults
  to `NULL`, which uses `target` as the 'boinet' package does. Takeda et
  al. (2018) used 0.40 with a cutoff of 0.90.

- p_eli_resp:

  Numeric scalar or `NULL`. Response probability of the rule above.
  Defaults to `NULL`, which uses `p_saf_resp` as the 'boinet' package
  does. Takeda et al. (2018) used 0.20 with a cutoff of 0.90.

- boinet_compatible:

  Logical scalar. Apply the rules of the 'boinet' package (version
  1.6.0) exactly. Defaults to `FALSE`, which keeps to Takeda et al.
  (2018), who do not allow dose skipping during escalation; see Details.

- prior:

  Numeric vector of length 6. Prior probabilities of the six hypotheses.
  Defaults to `rep(1 / 6, 6)`, the noninformative choice of the article.
  The third hypothesis, under which every decision is correct, does not
  enter the criterion.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. The estimates are the DLT and response rates in
which a pending patient counts by the fraction of the window followed.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. The decision needs a share
`min_completed_share` of the patients at the current dose who have
finished both assessments; until then the design waits.

When the DLT rate lies between `lambda1` and `lambda2` and the response
rate is at most `eta1`, the design goes to the dose with the highest
response rate among the current dose and its neighbors, an untried
higher dose being preferred, and a tie is broken at random: `next_dose`
then holds all tied doses. The maximum number of cohorts is not checked.
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
gives the limits of the decision in advance for every number of events.

When the design calls for an escalation and no higher dose is
admissible, the next cohort stays at the current dose, even when its
response data exclude it; when its DLT data exclude it, the next cohort
goes to the highest admissible dose below it.

## References

Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET:
Time-to-event Bayesian optimal interval design to accelerate
dose-finding based on both efficacy and toxicity outcomes.
Pharmaceutical Statistics, 19, 335-349.
[doi:10.1002/pst.1995](https://doi.org/10.1002/pst.1995)

## See also

[`sim_tite_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md),
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Two cohorts; windows of 30 days for DLTs and 45 days for responses
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 60, 70, 80),
  tox_time  = c(NA, NA, NA, NA, 75, NA),
  resp_time = c(NA, 30, NA, 85, 90, NA)
)
x <- tite_boin_et_next(target = 0.30, target_resp = 0.60,
                       patients = patients, time = 100, n_doses = 5,
                       window = 30, resp_window = 45)
x
#> TITE-BOIN-ET design: dose for the next cohort
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   DLT rate             : low at most 0.140, high at least 0.350
#>   response rate        : above 0.480 for a stay
#>   time                 : 100
#> 
#> Decision: de-escalate to dose 1
#>   The DLT rate at dose 2 is 0.375, at least lambda2 = 0.350, and the response
#>   rate is 0.818, above eta1 = 0.480: the rule calls for a de-escalation.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate      Status
#>     1        3       0    0     1    0.000      0.333        next
#>     2        3       1    1     2    0.375      0.818     current
#>     3        0       0    0     0        -          - not treated
#>     4        0       0    0     0        -          - not treated
#>     5        0       0    0     0        -          - not treated
x$next_dose
#> [1] 1
```
