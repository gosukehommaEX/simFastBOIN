# Operating Characteristics of the PoP Design in Several Scenarios

Run
[`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md)
for several true dose-toxicity curves with the same design, and collect
the results in one table.

## Usage

``` r
sim_pop_multi(
  target,
  scenarios,
  n_cohort,
  cohort_size,
  n_trials = 10000,
  start_dose = 1,
  cutoff_transition = 2.5,
  cutoff_exclusion = 5/24,
  titration = FALSE,
  n_earlystop = NULL,
  n_earlystop_rule = c("with_stay", "simple"),
  cutoff_eli = 0.95,
  n_elimination = 3,
  min_mtd_sample = 1,
  overdose_cutoff = NULL,
  keep_trials = FALSE,
  verbose = FALSE,
  seed = 123,
  paired = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.25.

- scenarios:

  A list of scenarios, each a numeric vector of true DLT probabilities
  or a list with the components `name` and `p_true`, as for
  [`sim_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md).
  Every scenario must have the same number of doses.

- n_cohort:

  Integer scalar. Number of cohorts in a trial.

- cohort_size:

  Integer scalar or vector. Number of patients per cohort. A scalar is
  used for every cohort. A vector shorter than `n_cohort` is padded with
  its last element and a longer one is truncated.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- start_dose:

  Integer scalar. Dose level for the first patient. Defaults to 1.

- cutoff_transition:

  Numeric scalar. The dose changes when the predictive Bayes factor
  falls below this value. Defaults to 2.5, the value of the article. See
  [`pop_cutoff`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_cutoff.md).

- cutoff_exclusion:

  Numeric scalar. Doses are excluded when the predictive Bayes factor
  falls below this value. Defaults to 5 / 24, the value of the article.
  With 0 no dose is excluded.

- titration:

  Logical scalar. Treat one patient per dose until the first DLT, as in
  the simulations of the article. Defaults to `FALSE`. See Details.

- n_earlystop:

  Integer scalar or `NULL`. The trial stops once this many patients have
  been treated at the current dose. Defaults to `NULL`, no such stop, as
  in the article.

- n_earlystop_rule:

  Character scalar, either `"with_stay"` or `"simple"`. Under
  `"with_stay"` the trial stops at `n_earlystop` only when the design
  would remain at the current dose. Under `"simple"` it stops as soon as
  the threshold is reached.

- cutoff_eli:

  Numeric scalar. A dose with `n_elimination` patients or more is not
  eligible as the MTD, with all higher doses, when the posterior
  probability that its DLT probability exceeds the target is above this
  value. Defaults to 0.95.

- n_elimination:

  Integer scalar. Number of patients a dose needs for this rule.
  Defaults to 3, as in the text of the article. See Details for cohorts
  of one or two patients.

- min_mtd_sample:

  Integer scalar. Smallest number of patients a dose must have been
  given to be selected as the MTD. Defaults to 1.

- overdose_cutoff:

  Numeric scalar or `NULL`. Doses with a true DLT probability above this
  value count as overdoses in the summary. Defaults to `NULL`, the
  target.

- keep_trials:

  Logical scalar. Keep the trial level data in the result. Defaults to
  `FALSE`.

- verbose:

  Logical scalar. Report the progress in messages. Defaults to `FALSE`.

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

An object of class `boin_oc_multi`, which is a list with components

- results:

  The result of
  [`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md)
  for every scenario.

- summary_table:

  Data frame with the true DLT rates, the selection percentages and the
  average numbers of patients and DLTs of every scenario.

- scenario_names:

  The names of the scenarios.

- n_doses:

  The number of doses.

- call:

  The call.

## Details

Every scenario is simulated with the same seed, as in
[`sim_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md).

## References

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

## See also

[`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md),
[`sim_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md)

## Examples

``` r
# Two of the scenarios of Table 3 of Fu, Zhou and Lee (2025)
res <- sim_pop_multi(
  target = 0.25,
  scenarios = list(
    "MTD at dose 2" = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
    "MTD at dose 3" = c(0.05, 0.10, 0.25, 0.32, 0.50, 0.60)
  ),
  n_cohort = 12,
  cohort_size = 3,
  n_trials = 300,
  seed = 123
)
res
#> PoP operating characteristics across 2 scenarios
#>   target DLT rate : 0.25
#>   trials each     : 300
#>   max sample size : 36
#> 
#>       Scenario              Item  DL1  DL2  DL3  DL4  DL5  DL6 Total / No MTD
#>  MTD at dose 2 True DLT rate (%) 10.0 25.0 40.0 60.0 70.0 80.0               
#>                 MTD selected (%) 11.7 68.7 17.7  1.7  0.0  0.0            0.3
#>                 Patients treated 10.7 17.0  6.9  1.0  0.0  0.0           35.7
#>                Patients with DLT  1.0  4.2  2.7  0.6  0.0  0.0            8.6
#>  MTD at dose 3 True DLT rate (%)  5.0 10.0 25.0 32.0 50.0 60.0               
#>                 MTD selected (%)  0.0 14.7 54.3 29.0  2.0  0.0            0.0
#>                 Patients treated  4.5  9.8 13.6  6.3  1.5  0.1           35.9
#>                Patients with DLT  0.2  0.9  3.4  1.9  0.8  0.1            7.3
```
