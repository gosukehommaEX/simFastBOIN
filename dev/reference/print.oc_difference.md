# Print the Differences Between Designs

Print the result of
[`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md):
one block per scenario and design, with one row per quantity.

## Usage

``` r
# S3 method for class 'oc_difference'
print(
  x,
  metrics = c("pct_correct", "pct_patients_correct", "pct_overdose_selected",
    "n_pts_overdose", "pct_no_selection", "total_n_pts", "duration"),
  digits = 2,
  scenarios = NULL,
  ...
)
```

## Arguments

- x:

  An object of class `oc_difference`.

- metrics:

  Character vector. The quantities to show, see
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md).
  Defaults to
  `c("pct_correct", "pct_patients_correct", "pct_overdose_selected", "n_pts_overdose", "pct_no_selection", "total_n_pts", "duration")`.

- digits:

  Integer scalar. Number of decimals. Defaults to 2.

- scenarios:

  Character vector. The names of the scenarios to show. Defaults to
  `NULL`, all of them, and only the averages over all scenarios for
  results of
  [`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md).

- ...:

  Further arguments, currently ignored.

## Value

`x`, invisibly.

## See also

[`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md),
[`plot.oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.oc_difference.md)

## Examples

``` r
scen <- list(c(0.10, 0.25, 0.40, 0.55))
truth <- oc_scenarios(scen, target = 0.30)
a <- sim_boin(target = 0.30, p_true = scen[[1]], n_cohort = 10,
              cohort_size = 3, n_trials = 300, seed = 1,
              keep_trials = TRUE, paired = TRUE)
b <- sim_boin(target = 0.30, p_true = scen[[1]], n_cohort = 10,
              cohort_size = 3, n_trials = 300, seed = 1,
              n_earlystop = 30, keep_trials = TRUE, paired = TRUE)
print(oc_difference("Stop at 18" = a, "Stop at 30" = b, truth = truth),
      metrics = c("pct_correct", "total_n_pts"))
#> Difference from the reference design
#> Overdose: true DLT probability above 0.3 
#> 
#> Scenario 1: Stop at 30 - Stop at 18 (paired trials)
#>                       Design Reference Difference    SE        95% CI
#> Correct selection (%)  54.33     54.67      -0.33 0.578 [-1.47, 0.80]
#> Patients               29.92     28.28       1.64 0.153  [1.34, 1.94]
#>                       Correlation Efficiency
#> Correct selection (%)        0.98       49.6
#> Patients                     0.44        1.5
```
