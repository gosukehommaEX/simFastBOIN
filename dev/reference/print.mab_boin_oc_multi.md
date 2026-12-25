# Print the Operating Characteristics of MAB-BOIN Across Scenarios

Display the table produced by
[`sim_mab_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin_multi.md),
with seven rows per scenario.

## Usage

``` r
# S3 method for class 'mab_boin_oc_multi'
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

  An object of class `mab_boin_oc_multi`.

- digits:

  Integer scalar. Number of decimal places. Defaults to 1.

- percent:

  Logical scalar. Express the average numbers of patients, backfilled
  patients, DLTs and responses at each dose as percentages of the trial
  totals. Defaults to `FALSE`.

- kable:

  Logical scalar. Print the table with
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html), for use
  in R Markdown. Defaults to `FALSE`.

- kable_format:

  Character scalar. Format passed to
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html). Defaults
  to `"pipe"`.

- ...:

  Further arguments, currently ignored.

## Value

The object `x`, invisibly.

## Examples

``` r
scenarios <- list(
  "Example" = list(p_true = c(0.03, 0.05, 0.20, 0.22, 0.45),
                   p_resp = c(0.05, 0.10, 0.50, 0.68, 0.70)),
  "Plateau" = list(p_true = c(0.05, 0.10, 0.15, 0.30, 0.45),
                   p_resp = c(0.10, 0.30, 0.45, 0.50, 0.52))
)
res <- sim_mab_boin_multi(
  target = 0.30, target_resp = 0.25, scenarios = scenarios,
  n_cohort = 10, cohort_size = 3, window = 1, accrual_rate = 3,
  n_trials = 100, seed = 1
)
print(res, digits = 2)
#> MAB-BOIN operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials each          : 100
#>   backfill dose        : epsilon-greedy
#>   cohorts              : 10 of size 3
#> 
#>  Scenario                   Item   DL1   DL2   DL3   DL4   DL5 Total / No OBD
#>   Example      True DLT rate (%)  3.00  5.00 20.00 22.00 45.00               
#>           True response rate (%)  5.00 10.00 50.00 68.00 70.00               
#>                 OBD selected (%)  2.00  3.00 46.00 44.00  5.00           0.00
#>                 Patients treated  9.47 10.09 11.75  8.56  4.66          44.53
#>              Patients backfilled  6.26  5.47  4.70  2.38  0.40          19.21
#>                Patients with DLT  0.19  0.52  2.34  1.80  2.13           6.98
#>           Patients with response  0.43  0.88  5.74  5.76  3.14          15.95
#>   Plateau      True DLT rate (%)  5.00 10.00 15.00 30.00 45.00               
#>           True response rate (%) 10.00 30.00 45.00 50.00 52.00               
#>                 OBD selected (%)  7.00 20.00 49.00 23.00  1.00           0.00
#>                 Patients treated 10.07 10.84 11.56  9.48  3.78          45.73
#>              Patients backfilled  6.29  6.19  4.96  1.89  0.18          19.51
#>                Patients with DLT  0.47  1.09  1.70  2.91  1.58           7.75
#>           Patients with response  1.04  3.29  5.50  4.80  1.89          16.52
```
