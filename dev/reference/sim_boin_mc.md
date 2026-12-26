# Operating Characteristics of the BOIN-MC Design

Simulate trials of the BOIN-MC design of Takeda and Kojima (2026) under
one scenario of DLT and response probabilities. The design looks for the
optimal biological dose (OBD) of a drug A alone and then, in the same
trial, together with a drug B, by running the backfill design BF-BOIN-ET
in a sequence of subtrials of the dose matrix.

## Usage

``` r
sim_boin_mc(
  target,
  target_resp,
  p_true,
  p_resp,
  n_cohort,
  cohort_size,
  window,
  accrual_rate,
  target_resp_comb = target_resp,
  resp_window = window,
  backfill = TRUE,
  comb_start = c("obd", "lowest"),
  accrual = c("uniform", "exponential", "fixed"),
  event_time = c("weibull", "uniform"),
  late_fraction = 0.5,
  resp_late_fraction = 0.5,
  resp_cor = 0.2,
  n_trials = 10000,
  n_earlystop = 12,
  n_elimination = 6,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  p_saf_resp_comb = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.95,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0,
  backfill_extension = 4 * window,
  boinmc_compatible = FALSE,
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

  Numeric scalar. Lowest response probability of interest of drug A
  alone. A dose is excluded when its response rate is likely below it,
  and the backfill doses start from the lowest dose whose response rate
  reaches the boundary `eta1` derived from it.

- p_true:

  Numeric matrix. True DLT probabilities, with one row per level of drug
  A and one column per level of drug B. The first column is drug A
  alone, so that at least two columns and two rows are needed.

- p_resp:

  Numeric matrix of the size of `p_true`. True response probabilities.

- n_cohort:

  Integer scalar. Maximum number of escalation cohorts in a subtrial.

- cohort_size:

  Integer scalar or vector. Number of patients per cohort. A scalar is
  used for every cohort. A vector shorter than `n_cohort` is padded with
  its last element and a longer one is truncated.

- window:

  Numeric scalar. Length of the DLT assessment window.

- accrual_rate:

  Numeric scalar. Average number of patients arriving per unit of time,
  in the same unit as `window`. The `accrual` argument of the 'boinet'
  package is the average time between arrivals, its inverse.

- target_resp_comb:

  Numeric scalar. The same as `target_resp` for the combinations.
  Defaults to `target_resp`.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

- backfill:

  Logical scalar. Backfill patients (`TRUE`, the default, the BOIN-MC-1
  design of the article) or turn away the patients who arrive while a
  cohort is observed (`FALSE`, BOIN-MC-2).

- comb_start:

  Character scalar. Level of drug A at which the combination starts:
  `"obd"` (the default) for the OBD of drug A alone, or the level below
  it when the OBD is the MTD, or `"lowest"` for the lowest level.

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
  patient. Defaults to 0.2, the default of the 'boinet' package.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- n_earlystop:

  Integer scalar. Number of patients at a dose, dose escalation and
  backfill together, that closes it to backfilling, and that ends the
  trial when it is reached at the current dose and the decision would
  keep the trial there. Defaults to 12, the default of the 'bfboinet'
  package.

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

- p_saf_resp:

  Numeric scalar or `NULL`. Response probability deemed subtherapeutic,
  used for the response boundary. Defaults to `0.6 * target_resp`.

- p_saf_resp_comb:

  Numeric scalar or `NULL`. The same as `p_saf_resp` for the
  combinations. Defaults to `0.6 * target_resp_comb`.

- cutoff_eli:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded, together with every higher dose, when the posterior
  probability that its DLT rate exceeds `target` is above this cutoff.
  Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded alone when the posterior probability that its response rate
  is below `target_resp` (`target_resp_comb` for a combination) is above
  this cutoff. Defaults to 0.95, the example of Takeda and Kojima
  (2026).

- psi00, psi11:

  Numeric scalars. Scores of a patient without DLT or response and of a
  patient with both, which define, with `psi_resp_no_dlt` and
  `psi_dlt_no_resp`, the utility used to choose the backfill dose and
  the OBD. Default to 40 and 60.

- psi_resp_no_dlt, psi_dlt_no_resp:

  Numeric scalars. Scores of a patient with a response and no DLT and of
  a patient with a DLT and no response. Default to 100 and 0. The
  'bfboinet' package calls them `ppsi10` and `ppsi01`.

- backfill_extension:

  Numeric scalar. Time, in the unit of `window`, during which
  backfilling continues in a subtrial once the DLT outcomes of its last
  cohort are known. Defaults to four times `window`, as in the program
  of the authors.

- boinmc_compatible:

  Logical scalar. Follow the program of Takeda and Kojima, with which
  the tables of the article were made, where it departs from the
  article, see Details. Defaults to `FALSE`.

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

An object of class `boin_mc_oc`, which is a list with components

- design:

  `"BOIN-MC"`, or `"BOIN-MC without backfill"`.

- target, target_resp, target_resp_comb, p_true, p_resp:

  The targets and the scenario.

- n_rows, n_cols, n_trials:

  Numbers of levels of drug A and of drug B, the latter including drug A
  alone, and of simulated trials.

- lambda1, lambda2, eta1, eta1_comb:

  The escalation and de-escalation boundaries of the DLT rate, and the
  boundaries of the response rate of drug A alone and of the
  combinations.

- sel_percent:

  Matrix of the percentages of trials selecting each combination as the
  OBD.

- percent_no_obd:

  Percentage of trials selecting none.

- n_pts_dose, n_bf_dose, n_tox_dose, n_resp_dose:

  Matrices of the average numbers of patients, of backfilled patients
  among them, of DLTs and of responses.

- total_n_pts, total_n_bf, total_n_tox, total_n_resp:

  Their averages per trial.

- duration, duration_mono:

  Average duration of the trial and of its part with drug A alone. A
  subtrial starts when the last patient of the previous one has finished
  both assessments.

- mean_subtrials:

  Average number of subtrials.

- mono_mtd_percent, mono_obd_percent:

  Percentages of trials in which each level of drug A is the MTD and the
  OBD after the first subtrial, which decide where the combination
  starts.

- true_obd:

  Matrix with the levels of the combinations of the highest true utility
  among those with a DLT probability of at most `target`. Level 0 of
  drug B is drug A alone.

- pct_true_obd_selected, pct_patients_true_obd:

  Percentage of trials selecting such a combination, and of patients
  treated there.

- overdose:

  List with the combinations above `target` and the percentages of
  trials selecting them and of patients treated there.

- stop_reason_percent:

  Percentage of trials ending for each reason, see Details.

- settings:

  List of the design parameters.

- call:

  The matched call.

- trials:

  When `keep_trials` is `TRUE`, a list with the arrays `n_pts`, `n_bf`,
  `n_tox` and `n_resp` (trial by level of drug A by level of drug B),
  and the vectors `mono_mtd`, `mono_obd`, `start` (level of drug A at
  which the combination starts), `step`, `n_subtrials`, `stop_reason`,
  `obd_a`, `obd_b`, `duration_mono` and `duration`.

## Details

**Subtrials.** The levels of drug A are A1, A2, ... and those of drug B
are B0 (drug A alone), B1, ..., BM. Every subtrial runs along a path on
which the DLT probability increases, with the rules of
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
its own cohorts and no data of the other subtrials.

1.  Drug A alone, from A1B0. The MTD is the tried dose whose DLT rate,
    made monotone, is closest to `target`, and the OBD is the dose up to
    it with the highest utility.

2.  From (A\*, B1) to (A\*, BM), then with BM up to the MTD of drug A
    alone. A\* is the OBD of drug A alone when it is below the MTD, the
    level below it when it is the MTD, and A1 when there is none below.

3.  When the DLT rate at (A\*, B1) is at most `lambda1`, at every level
    B(M-1), ..., B1 of drug B with a DLT rate of at most `lambda1` at
    A\*, the levels of drug A above A\* up to the MTD. Otherwise B1 to
    BM at the level of drug A below A\*, and at still lower levels as
    long as the DLT rate with B1 is above `lambda1`. A level of drug B
    without patients at A\*, which can happen when the second subtrial
    ends early, has no DLT rate and is passed over.

[`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md)
gives the next subtrial of a trial. At the end
[`boin_mc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md)
selects the OBD, a combination or a dose of drug A alone, from the data
of all subtrials.

A subtrial takes at most `n_cohort` cohorts, and a dose or combination
takes no more backfilled patients once it has `n_earlystop` patients.
The outcomes used after a subtrial are the final ones of all its
patients.

Within a subtrial, patients still under assessment count as patients
without the event when a dose is excluded, see
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md).
A subtrial ends when the decision is to escalate, no higher dose of its
path is admissible and the response data exclude the current one, and it
goes to the highest admissible lower dose when the DLT data exclude the
current one. The article does not describe these cases; with
`boinmc_compatible = TRUE` the next cohort stays at the dose, as in the
program of the authors.

The isotonic regression behind the final selection gives every
combination the same weight, as
[`boin_mc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md)
describes; the functions for the BOIN design of combinations, such as
[`comb_boin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_select_mtd.md),
weight the combinations by their numbers of patients.

**End of a trial.** The reasons are `"no_monotherapy_obd"`, when the
first subtrial gives no OBD, which also selects none at the end,
`"combinations_excluded"`, when every combination of the second subtrial
is excluded, and `"completed"`. The article says that a trial ends when
all doses of a subtrial are excluded, but not whether this holds for the
later subtrials; here, as in the program of the authors, the sequence
goes on after a later subtrial, and the OBD is selected from the data
collected.

**Differences from the program of the authors.** The rules above follow
the article. With `boinmc_compatible = TRUE` the trials follow the
program published by Takeda and Kojima
(<https://github.com/masahikoji/BOIN-MC>) instead:

- After a subtrial, the outcomes known at its last decision are used,
  and patients still under assessment count as patients without the
  event.

- A dose is excluded for its response data when the response rate is
  likely below `p_saf_resp` (`p_saf_resp_comb`), not below `target_resp`
  (`target_resp_comb`).

- The MTD of drug A alone is chosen by the rule of the BOIN design. When
  the DLT data exclude the lowest combination of the second subtrial by
  this rule, the trial ends.

- When the MTD of drug A alone is the lowest dose, the second subtrial
  has the combination (A1, BM) twice in a row, and only the data of its
  second entry are kept.

- The third step ends at the first level of drug B with a DLT rate above
  `lambda1`.

- From the second backfilled patient after a decision on, the response
  rates behind the choice of the dose divide by the effective number of
  patients of the highest tried dose at that decision, instead of that
  of each dose.

- At the end, combinations without patients below the first one tried at
  a level of drug B take its DLT rate, and a combination whose DLT data
  are unacceptable gets a rate of 0.999, with every combination above
  it, before the isotonic regression. The MTDC is chosen among the
  combinations with patients, the response data exclude no combination,
  and ties go to the highest levels.

One point of that program is not followed: it selects the MTD and the
OBD of drug A alone by separate regressions, so that the OBD can be
above the MTD in a few trials. The OBD is kept at or below the MTD here,
as in the article.

The published tables were moreover made with settings that differ from
those stated in the article: `target_resp_comb = 0.60`,
`cutoff_eli_resp = 0.90` and 14 patients per 28 days, not one per 14
days, and the duration without backfilling is not simulated. See
`inst/reproduce/reproduce_TakedaKojima2026.R`.

## References

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. Statistical Methods in Medical
Research, 35(12), 2597-2614.
[doi:10.1177/09622802261488216](https://doi.org/10.1177/09622802261488216)

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A Backfill
Bayesian Optimal Interval Design Using Efficacy and Toxicity Outcomes
for Dose Optimization. Pharmaceutical Statistics, 24(2), e2470.
[doi:10.1002/pst.2470](https://doi.org/10.1002/pst.2470)

## See also

[`sim_boin_mc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md),
[`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md),
[`boin_mc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md),
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)

## Examples

``` r
# Scenario 1 of Takeda and Kojima (2026): five levels of drug A, alone (B0)
# and with two levels of drug B
p_true <- cbind(B0 = c(0.01, 0.04, 0.11, 0.15, 0.30),
                B1 = c(0.05, 0.10, 0.15, 0.30, 0.45),
                B2 = c(0.07, 0.13, 0.30, 0.45, 0.55))
p_resp <- cbind(B0 = c(0.10, 0.20, 0.30, 0.40, 0.60),
                B1 = c(0.20, 0.30, 0.40, 0.60, 0.65),
                B2 = c(0.30, 0.40, 0.60, 0.65, 0.70))
oc <- sim_boin_mc(target = 0.30, target_resp = 0.25, p_true = p_true,
                  p_resp = p_resp, n_cohort = 10, cohort_size = 3,
                  window = 1, resp_window = 2, accrual_rate = 2,
                  n_trials = 200, seed = 1)
oc
#> BOIN-MC operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   dose levels          : 5 of drug A, 2 of drug B (B0 is drug A alone)
#>   trials               : 200
#>   cohorts per subtrial : 10 of size 3
#>   lambda1/lambda2      : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#>   windows              : 1 (DLT), 2 (response); accrual 2 per unit of time
#>   combination starts at: the OBD of drug A alone, or below it
#> 
#>                    Item Drug A   B0   B1   B2
#>       True DLT rate (%)     A1  1.0  5.0  7.0
#>                             A2  4.0 10.0 13.0
#>                             A3 11.0 15.0 30.0
#>                             A4 15.0 30.0 45.0
#>                             A5 30.0 45.0 55.0
#>  True response rate (%)     A1 10.0 20.0 30.0
#>                             A2 20.0 30.0 40.0
#>                             A3 30.0 40.0 60.0
#>                             A4 40.0 60.0 65.0
#>                             A5 60.0 65.0 70.0
#>        OBD selected (%)     A1  0.0  0.5  1.0
#>                             A2  3.0  1.0  4.0
#>                             A3  8.5  4.0 13.5
#>                             A4 15.0 16.5  4.5
#>                             A5 27.0  1.0  0.5
#>        Patients treated     A1  4.6  0.4  0.6
#>                             A2  6.5  2.0  2.8
#>                             A3  8.2  8.8  8.9
#>                             A4  9.3 10.9  4.9
#>                             A5  9.6  2.0  0.8
#>       Patients with DLT     A1  0.0  0.0  0.1
#>                             A2  0.3  0.2  0.3
#>                             A3  0.9  1.2  2.7
#>                             A4  1.2  3.2  2.1
#>                             A5  3.0  1.0  0.4
#>  Patients with response     A1  0.5  0.1  0.2
#>                             A2  1.3  0.6  1.1
#>                             A3  2.5  3.5  5.4
#>                             A4  3.6  6.6  3.2
#>                             A5  5.7  1.2  0.4
#> 
#> No OBD selected                      : 0%
#> Trials with a combination            : 100%
#> Average number of patients           : 80.1
#>   of which backfilled                : 17.7
#> Average number of subtrials          : 3.04
#> Average duration                     : 51.5
#>   with drug A alone                  : 23.1
#> 
#> True OBD (highest true utility)      : A5B0, A4B1, A3B2
#>   Selected as the OBD                : 57%
#>   Patients treated there             : 36.6%
#> Combinations above the target DLT    : 3 of 15
#>   Selected as the OBD                : 6%
#>   Patients treated there             : 9.6%
```
