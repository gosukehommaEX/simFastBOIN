# Print the Operating Characteristics of BARD Across Scenarios

Print the results of
[`sim_bard_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md)
as one table with eleven rows per scenario.

## Usage

``` r
# S3 method for class 'bard_oc_multi'
print(
  x,
  digits = 1,
  percent = FALSE,
  kable = FALSE,
  kable_format = "pipe",
  ...
)
```

## Arguments

- x:

  An object of class `bard_oc_multi` from
  [`sim_bard_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md).

- digits:

  Integer scalar. Number of decimal places. Defaults to 1.

- percent:

  Logical scalar. Show the average numbers of patients as percentages of
  the total. Defaults to `FALSE`.

- kable:

  Logical scalar. Print the table through
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html). Defaults
  to `FALSE`.

- kable_format:

  Character scalar passed to
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) as
  `format`. Defaults to `"pipe"`.

- ...:

  Further arguments, ignored.

## Value

`x`, invisibly.

## See also

[`sim_bard_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md)

## Examples

``` r
scenarios <- list(
  "A" = list(p_true = c(0.04, 0.12, 0.25), p_resp = c(0.15, 0.18, 0.35)),
  "B" = list(p_true = c(0.04, 0.12, 0.25), p_resp = c(0.18, 0.35, 0.35))
)
res <- sim_bard_multi(
  target = 0.25, scenarios = scenarios, n_cohort = 6, cohort_size = 3,
  window = 1, accrual_rate = 3, n_earlystop = 9, n_trials = 200, seed = 1
)
print(res, percent = TRUE)
#> BARD operating characteristics across 2 scenarios
#>   target DLT rate      : 0.25
#>   trials each          : 200
#>   lambda_e / lambda_d  : 0.1968 / 0.2984
#>   Stage 1              : up to 18 patients, backfill up to 12 per dose
#>   Stage 2              : 40 patients with those of Stage 1
#>   randomization        : minimization with probability 0.95
#> 
#>  Scenario                       Item  DL1  DL2  DL3 Total / None
#>         A          True DLT rate (%)  4.0 12.0 25.0             
#>               True response rate (%) 15.0 18.0 35.0             
#>                     MTD selected (%)  4.0 41.5 54.5          0.0
#>             OBD by response rate (%) 33.5 23.5 43.0          0.0
#>                   OBD by utility (%) 28.0 28.0 44.0          0.0
#>                 Patients treated (%) 28.1 44.2 27.8         44.1
#>              Patients in Stage 1 (%) 32.0 43.3 24.7         22.1
#>              Patients backfilled (%) 43.4 56.6  0.0          5.0
#>              Patients in Stage 2 (%) 24.1 45.0 30.9         21.9
#>                Patients with DLT (%)  8.4 40.2 51.4          6.1
#>           Patients with response (%) 19.1 35.7 45.2          9.8
#>         B          True DLT rate (%)  4.0 12.0 25.0             
#>               True response rate (%) 18.0 35.0 35.0             
#>                     MTD selected (%)  5.5 37.0 57.5          0.0
#>             OBD by response rate (%) 12.0 75.5 12.5          0.0
#>                   OBD by utility (%) 12.0 76.0 12.0          0.0
#>                 Patients treated (%) 28.1 43.2 28.7         44.2
#>              Patients in Stage 1 (%) 33.1 43.0 23.9         23.1
#>              Patients backfilled (%) 44.8 55.2  0.0          6.1
#>              Patients in Stage 2 (%) 22.6 43.3 34.0         21.1
#>                Patients with DLT (%)  8.9 38.7 52.5          6.1
#>           Patients with response (%) 17.2 50.9 32.0         13.5
```
