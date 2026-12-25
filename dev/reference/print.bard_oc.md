# Print the Operating Characteristics of BARD

Print the true rates, the percentages of trials that select each dose as
the MTD and as the optimal biological dose, the average numbers of
patients, the average duration and the balance of the two doses.

## Usage

``` r
# S3 method for class 'bard_oc'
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

  An object of class `bard_oc` from
  [`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md).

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

## Details

The last column holds the total over the doses, and in the selection
rows the percentage of trials that select no dose. The factors that
enter the minimization are marked with an asterisk.

## See also

[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md)

## Examples

``` r
oc <- sim_bard(
  target = 0.25, p_true = c(0.04, 0.12, 0.25),
  p_resp = c(0.15, 0.35, 0.35), n_cohort = 6, cohort_size = 3, window = 1,
  accrual_rate = 3, n_earlystop = 9, n_trials = 200, seed = 1
)
print(oc, digits = 2)
#> BARD operating characteristics
#>   target DLT rate      : 0.25
#>   trials               : 200
#>   lambda_e / lambda_d  : 0.1968 / 0.2984
#>   Stage 1              : up to 18 patients, backfill up to 12 per dose
#>   Stage 2              : 40 patients with those of Stage 1
#>   randomization        : minimization with probability 0.95
#> 
#>                            DL1   DL2   DL3 Total / None
#> True DLT rate (%)         4.00 12.00 25.00             
#> True response rate (%)   15.00 35.00 35.00             
#> MTD selected (%)          5.00 40.50 54.50         0.00
#> OBD by response rate (%) 11.00 73.50 15.00         0.50
#> OBD by utility (%)       11.00 75.00 13.50         0.50
#> Patients treated         12.46 19.09 12.08        43.63
#> Patients in Stage 1       7.42  9.83  5.34        22.59
#> Patients backfilled       2.32  3.31  0.00         5.62
#> Patients in Stage 2       5.04  9.26  6.74        21.04
#> Patients with DLT         0.53  2.42  3.14         6.08
#> Patients with response    1.83  6.76  4.16        12.75
#> 
#> Trials that compare two doses         : 95%
#> Average duration (Stage 1 + Stage 2)  : 18.05 (10.03 + 8.02)
#> Imbalance of the factors (% points)   : X1* 2.81, X2* 3.03, X3 12.93
#> Difference in the numbers of patients : 0.58
```
