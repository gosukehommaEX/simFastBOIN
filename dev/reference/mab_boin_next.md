# Next Dose in a MAB-BOIN Trial

Decide the dose of the next cohort of a trial run with the multi-armed
bandits backfill BOIN (MAB-BOIN) design of Kojima and Takeda (2026), or,
while the last cohort is still under assessment, the dose for a patient
who arrives now, from the entry and event times of the patients so far.
The rules are those of
[`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
mab_boin_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  algorithm = c("epsilon_greedy", "ucb", "thompson"),
  safe_range = c("interim", "below"),
  require_response = FALSE,
  n_earlystop = 12,
  n_elimination = 6,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.95
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability.

- target_resp:

  Numeric scalar. Lowest response probability of interest. A dose is
  excluded when its response rate is likely below it.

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

- algorithm:

  Character string. Algorithm that chooses the backfill dose:
  `"epsilon_greedy"` (the default) for the highest posterior mean of the
  response rate, `"ucb"` for the highest upper confidence bound, and
  `"thompson"` for the highest of one draw from the posterior
  distribution of the response rate of every candidate dose.

- safe_range:

  Character string. Highest dose open to backfilling. With `"interim"`
  (the default), the rule of the article, the DLT rate at the current
  dose is evaluated when the patient arrives, and the highest safe dose
  is the current dose, the dose below it or the dose two levels below it
  when that rate calls for an escalation, a stay or a de-escalation.
  With `"below"`, every dose below the current dose is safe, whatever
  the interim DLT rate; see Details.

- require_response:

  Logical scalar. Backfill only once a response has been observed at one
  of the safe doses. Defaults to `FALSE`.

- n_earlystop:

  Integer scalar. Number of patients at a dose, dose escalation and
  backfill together, that closes it to backfilling, and that ends the
  trial when it is reached at the current dose and the decision would
  keep the trial there. Defaults to 12, the value of Kojima and Takeda
  (2026).

- n_elimination:

  Integer scalar. Number of patients a dose needs before it can be
  excluded. Defaults to 6.

- p_saf:

  Numeric scalar or `NULL`. Highest DLT probability deemed
  subtherapeutic, used for the escalation boundary. Defaults to
  `0.6 * target`.

- p_tox:

  Numeric scalar or `NULL`. Lowest DLT probability deemed overly toxic,
  used for the de-escalation boundary. Defaults to `1.4 * target`.

- cutoff_eli:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded, together with every higher dose, when the posterior
  probability that its DLT rate exceeds `target` is above this cutoff.
  Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. Such a dose is excluded alone when the posterior
  probability that its response rate is below `target_resp` is above
  this cutoff. Defaults to 0.95.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md).
While the design waits, `backfill` holds the values of the algorithm for
the candidate doses, which the column `value` of `doses` repeats.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. The dose of the next cohort is given
once none of the DLT assessments of the last cohort is pending. As in
the simulations and in the example of Kojima and Takeda (2026),
backfilling goes on until the DLT window of the last patient of the
cohort ends, unless every patient of the cohort has had a DLT; a
backfill dose is given as well when a DLT has ended the assessments
before. Doses once excluded stay excluded, so the function takes the
earlier decisions again, at the entry of the first patient of every
cohort.

The probabilities of the exclusion rules count the patients still under
assessment as patients without the event. When the responses are
assessed for a long time, a dose can therefore be excluded for its
response data before the responses are seen, and it is not reopened when
they follow; a remark tells how many of its patients are still under
assessment. When no higher dose is admissible and the response data
exclude the current dose, the trial stops, as described in
[`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md).

With `algorithm = "thompson"` the values are random draws from the
random number generator of R: call
[`set.seed`](https://rdrr.io/r/base/Random.html) first to document an
assignment. A single candidate is chosen without a draw, and its value
is the posterior mean.

Kojima and Takeda (2026) follow the patients of one trial in their
supporting information. The function gives the same doses and estimates,
except for one dose for which the supporting information prints 0.200
where its data give 2 / 7. The example goes on backfilling a dose with
12 patients, so that it needs a higher `n_earlystop` than the default,
the value of the simulations of the article.

## References

Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
optimal interval design. Journal of Biopharmaceutical Statistics, 36(6),
1699-1712.
[doi:10.1080/10543406.2025.2602463](https://doi.org/10.1080/10543406.2025.2602463)

## See also

[`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# The first two cohorts of the trial in the supporting information of
# Kojima and Takeda (2026), with two patients backfilled at dose 1
patients <- data.frame(
  dose      = c(1, 1, 1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, NA, NA, 2, 2, 2),
  enter     = c(1, 11, 31, 41, 51, 61, 81, 91),
  tox_time  = NA,
  resp_time = c(NA, NA, NA, 41, NA, NA, 81, NA)
)

# The patient who arrives on day 101 is backfilled at dose 2
x <- mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
                   time = 101, n_doses = 6, window = 30, resp_window = 45)
x
#> MAB-BOIN design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   algorithm       : epsilon-greedy
#>   time            : 101
#> 
#> Decision: wait before treating the next cohort
#>   2 of the 3 patients of the last cohort at dose 2 are still under assessment
#>   for DLTs.
#> 
#> Backfill: a patient who arrives now is treated at dose 2
#>   The DLT rate at dose 2 is 0.000, at most lambda1 = 0.236, so the safe range
#>   is doses 1 and 2. Of the candidates, doses 1 and 2, dose 2 has the highest
#>   posterior mean of the response rate.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate Value            Status
#>     1        5       0    0     1    0.000      0.200 0.286           treated
#>     2        3       3    0     1    0.000      0.474 0.486 current, backfill
#>     3        0       0    0     0        -          -     -       not treated
#>     4        0       0    0     0        -          -     -       not treated
#>     5        0       0    0     0        -          -     -       not treated
#>     6        0       0    0     0        -          -     -       not treated
x$backfill$dose
#> [1] 2

# The upper confidence bound chooses the same dose
mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
              time = 101, n_doses = 6, window = 30, resp_window = 45,
              algorithm = "ucb")$backfill
#> $dose
#> [1] 2
#> 
#> $values
#>   dose     value
#> 1    1 0.7286204
#> 2    2 1.1681047
#> 
#> $reason
#> [1] "The DLT rate at dose 2 is 0.000, at most lambda1 = 0.236, so the safe range is doses 1 and 2. Of the candidates, doses 1 and 2, dose 2 has the highest upper confidence bound."
#> 
```
