# Operating Characteristics of the BOIN-MC Design Across Scenarios

Run
[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md)
for several scenarios of DLT and response probabilities with the same
design and collect the results in one table.

## Usage

``` r
sim_boin_mc_multi(
  target,
  target_resp,
  scenarios,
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

- scenarios:

  List of scenarios. Each element is a list with the matrices `p_true`
  and `p_resp` (one row per level of drug A, one column per level of
  drug B, the first of which is drug A alone), and optionally `name`.
  Names of the list are used when `name` is absent. All scenarios must
  have the same numbers of levels.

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

An object of class `boin_mc_oc_multi`, which is a list with components

- results:

  Named list of `boin_mc_oc` objects, one per scenario.

- summary_table:

  Data frame with one row per scenario, as shown by
  [`print.boin_mc_oc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin_mc_oc_multi.md).

- scenario_names:

  Character vector of scenario names.

- n_rows, n_cols:

  Numbers of levels of drug A, and of drug B including drug A alone.

- call:

  The matched call.

## Details

Every scenario is simulated with the same `seed`, so that a scenario
simulated here matches the same scenario simulated on its own with
[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md).

## References

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. Statistical Methods in Medical
Research, 35(12), 2597-2614.
[doi:10.1177/09622802261488216](https://doi.org/10.1177/09622802261488216)

## See also

[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md),
[`print.boin_mc_oc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin_mc_oc_multi.md)

## Examples

``` r
# Scenarios 1 and 4 of Takeda and Kojima (2026)
scenarios <- list(
  "Scenario 1" = list(
    p_true = cbind(c(0.01, 0.04, 0.11, 0.15, 0.30),
                   c(0.05, 0.10, 0.15, 0.30, 0.45),
                   c(0.07, 0.13, 0.30, 0.45, 0.55)),
    p_resp = cbind(c(0.10, 0.20, 0.30, 0.40, 0.60),
                   c(0.20, 0.30, 0.40, 0.60, 0.65),
                   c(0.30, 0.40, 0.60, 0.65, 0.70))),
  "Scenario 4" = list(
    p_true = cbind(c(0.15, 0.30, 0.45, 0.55, 0.65),
                   c(0.30, 0.45, 0.55, 0.65, 0.75),
                   c(0.45, 0.60, 0.70, 0.80, 0.85)),
    p_resp = cbind(c(0.30, 0.60, 0.60, 0.60, 0.60),
                   c(0.40, 0.60, 0.60, 0.60, 0.60),
                   c(0.50, 0.60, 0.60, 0.60, 0.60)))
)
res <- sim_boin_mc_multi(target = 0.30, target_resp = 0.25,
                         scenarios = scenarios, n_cohort = 10,
                         cohort_size = 3, window = 1, resp_window = 2,
                         accrual_rate = 2, n_trials = 100, seed = 1)
res
#> BOIN-MC operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   dose levels          : 5 of drug A, 2 of drug B (B0 is drug A alone)
#>   trials               : 100
#>   cohorts per subtrial : 10 of size 3
#>   lambda1/lambda2      : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#>   windows              : 1 (DLT), 2 (response); accrual 2 per unit of time
#>   combination starts at: the OBD of drug A alone, or below it
#> 
#>    Scenario         True OBD OBD selected (%) Patients at OBD (%) No OBD (%)
#>  Scenario 1 A5B0, A4B1, A3B2               58                36.4          0
#>  Scenario 4             A2B0               52                24.3          1
#>  Above limit selected (%) Patients above limit (%) Patients DLTs Responses
#>                         6                     11.0     79.4 16.7      36.4
#>                        14                     29.9     46.9 15.3      22.2
#>  Duration
#>      51.3
#>      32.1
```
