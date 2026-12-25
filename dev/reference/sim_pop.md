# Operating Characteristics of the PoP Design

Simulate trials of the posterior predictive (PoP) design of Fu, Zhou and
Lee (2025), which compares the current dose with the target by a
predictive Bayes factor, and summarize how often each dose is selected
as the MTD and how the patients are distributed over the doses.

## Usage

``` r
sim_pop(
  target,
  p_true,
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

- p_true:

  Numeric vector. True DLT probability at each dose level, in increasing
  dose order.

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

An object of class `c("pop_oc", "boin_oc")`, a list with the components
of the result of
[`sim_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md),
except for `lambda_e` and `lambda_d`, and in addition

- design:

  The name of the design, `"PoP"`.

- cutoff_transition, cutoff_exclusion:

  The cutoffs of the predictive Bayes factor.

- boundary:

  The `pop_boundary` object used.

## Details

The trials are simulated by
[`pop_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_simulate.md).
The MTD is selected as in the BOIN design, by isotonic regression and
with the elimination rule of `cutoff_eli`, see
[`boin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md).
The exclusion of doses during the trial concerns the treatment of
patients only: a trial that ends because the highest dose is excluded as
subtherapeutic can select that dose as the MTD.

With cohorts of one or two patients a trial can end because the lowest
dose is excluded as too toxic after two patients. With the default of
`n_elimination` this dose can still be selected. The simulations of the
article apply the elimination rule to any number of patients, that is
`n_elimination = 1`, and select no dose in this case. Cohorts of three
patients or more give the same results either way.

The operating characteristics of the article are those with
`titration = TRUE`, `n_elimination = 1` and cohorts of one patient (see
`inst/reproduce/reproduce_Fu2025.R`).

The result can be passed to
[`oc_results`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_results.md)
and
[`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md),
where it appears under the name PoP.

## References

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

## See also

[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md),
[`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md),
[`pop_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_simulate.md),
[`sim_pop_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop_multi.md),
[`sim_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)

## Examples

``` r
# Scenario 2 of Table 3 of Fu, Zhou and Lee (2025)
oc <- sim_pop(
  target = 0.25,
  p_true = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
  n_cohort = 36,
  cohort_size = 1,
  titration = TRUE,
  n_elimination = 1,
  n_trials = 500,
  seed = 123
)
oc
#> PoP operating characteristics
#>   target DLT rate : 0.25
#>   trials          : 500
#>   cohorts         : 36 of size 1
#>   max sample size : 36
#>   cutoffs         : 2.5 (transition), 0.2083 (exclusion)
#> 
#>                    DL1  DL2  DL3  DL4  DL5  DL6 Total / No MTD
#> True DLT rate (%) 10.0 25.0 40.0 60.0 70.0 80.0               
#> MTD selected (%)  14.4 67.0 18.0  0.2  0.0  0.0            0.4
#> Patients treated   8.5 16.2  8.7  1.8  0.3  0.1           35.6
#> Patients with DLT  0.8  4.0  3.4  1.1  0.2  0.1            9.8
#> 
#> Doses above a true DLT rate of 0.25: DL3, DL4, DL5, DL6
#>   Patients treated there              : 30.7%
#>   Trials treating any patient there   : 79.2%
#>   Trials treating over 60% there      : 16.8%
#>   Trials treating over 80% there      : 7%
#>   Trials selecting an MTD there       : 18.2%
```
