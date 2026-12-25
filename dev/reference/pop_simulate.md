# Simulate PoP Trials

Run the posterior predictive (PoP) design of Fu, Zhou and Lee (2025)
over many simulated trials and return the patient and DLT counts at
every dose. This is the simulation engine behind
[`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md),
exposed for users who want the raw trial data.

## Usage

``` r
pop_simulate(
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

An object of class `c("pop_trials", "boin_trials")`, which is a list
with components

- n_pts:

  Integer matrix, `n_trials` by number of doses, of patients treated.

- n_tox:

  Integer matrix of the same shape, of DLTs observed.

- eliminated:

  Logical matrix of the same shape, marking doses excluded as too toxic
  during the trial.

- subtherapeutic:

  Logical matrix of the same shape, marking doses excluded as
  subtherapeutic during the trial.

- cohorts_used:

  Integer vector of cohorts completed in each trial, without the
  patients of the titration.

- stop_reason:

  Character vector giving why each trial ended.

- boundary:

  The `pop_boundary` object used.

- design:

  The name of the design, `"PoP"`.

- settings:

  List of the design parameters.

## Details

After every cohort the decision is read from the boundaries of
[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md).
Doses are excluded first; the trial ends when no dose is left. The dose
then moves by one level, unless the next dose in that direction does not
exist or has been excluded, in which case the next cohort is treated at
the current dose. The last cohort is cut short when the maximum sample
size, the sum of the cohort sizes, is reached.

With `titration = TRUE` one patient is treated at each dose from the
starting dose upward until the first DLT or until the highest dose has
been reached. The first DLT is followed by the decision for one patient,
which is a de-escalation by one level with the default cutoffs, and
without a DLT the trial goes on at the highest dose. Full cohorts
follow, the patients of the titration count toward the maximum sample
size, and no dose is excluded during the titration. The article does not
describe these details; they follow the program of its authors. This
titration differs from that of
[`boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md),
which fills up the cohort at the dose of the first DLT.

One uniform variate is drawn per patient, in enrollment order. Possible
values of `stop_reason` are `"all_doses_excluded"`, `"n_earlystop"` and
`"max_sample_size"`.

## References

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

## See also

[`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md),
[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md),
[`boin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md)

## Examples

``` r
trials <- pop_simulate(
  target = 0.25,
  p_true = c(0.05, 0.10, 0.25, 0.32, 0.50, 0.60),
  n_cohort = 12,
  cohort_size = 3,
  n_trials = 200,
  seed = 123
)
trials
#> Simulated PoP trials
#>   trials          : 200
#>   doses           : 6
#>   target DLT rate : 0.25
#>   cohorts         : 12 of size 3
#>   max sample size : 36
#> 
#> Average per trial:
#>                   DL1   DL2   DL3  DL4  DL5  DL6
#> Patients treated 4.64 10.08 13.65 6.04 1.41 0.03
#> DLTs observed    0.25  0.88  3.44 1.83 0.80 0.03
#> 
#> Stopping reason (%):
#> 
#> all_doses_excluded    max_sample_size 
#>                2.5               97.5 

head(trials$n_pts)
#>      DL1 DL2 DL3 DL4 DL5 DL6
#> [1,]   3  18  15   0   0   0
#> [2,]   3  18  15   0   0   0
#> [3,]   9   9  18   0   0   0
#> [4,]   3   9  12  12   0   0
#> [5,]   3   9  21   3   0   0
#> [6,]   3   3   6  18   6   0
table(trials$stop_reason)
#> 
#> all_doses_excluded    max_sample_size 
#>                  5                195 
```
