# Print the Operating Characteristics of the MAB-BOIN Design

Display the summary produced by
[`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md)
as a table with one column per dose.

## Usage

``` r
# S3 method for class 'mab_boin_oc'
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

  An object of class `mab_boin_oc`.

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
oc <- sim_mab_boin(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.03, 0.05, 0.20, 0.22, 0.45),
  p_resp = c(0.05, 0.10, 0.50, 0.68, 0.70),
  n_cohort = 10, cohort_size = 3, window = 1, accrual_rate = 3,
  n_trials = 200, seed = 1
)
print(oc, digits = 2)
#> MAB-BOIN operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 200
#>   cohorts              : 10 of size 3
#>   patients per dose    : 12 at most with backfill
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   backfill dose        : epsilon-greedy, safe doses from the interim DLT rate
#> 
#>                         DL1   DL2   DL3   DL4   DL5 Total / No OBD
#> True DLT rate (%)      3.00  5.00 20.00 22.00 45.00               
#> True response rate (%) 5.00 10.00 50.00 68.00 70.00               
#> OBD selected (%)       2.50  2.50 46.50 44.00  3.50           1.00
#> Patients treated       9.44 10.11 11.91  8.55  4.50          44.51
#> Patients backfilled    6.18  5.54  4.84  2.38  0.35          19.29
#> Patients with DLT      0.24  0.48  2.42  1.77  2.09           7.01
#> Patients with response 0.43  0.94  5.96  5.77  3.08          16.16
#> 
#> Trials stopped early: 1%
#> Average trial duration: 15.99
print(oc, percent = TRUE)
#> MAB-BOIN operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 200
#>   cohorts              : 10 of size 3
#>   patients per dose    : 12 at most with backfill
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   backfill dose        : epsilon-greedy, safe doses from the interim DLT rate
#> 
#>                             DL1  DL2  DL3  DL4  DL5 Total / No OBD
#> True DLT rate (%)           3.0  5.0 20.0 22.0 45.0               
#> True response rate (%)      5.0 10.0 50.0 68.0 70.0               
#> OBD selected (%)            2.5  2.5 46.5 44.0  3.5            1.0
#> Patients treated (%)       21.2 22.7 26.8 19.2 10.1           44.5
#> Patients backfilled (%)    32.0 28.7 25.1 12.3  1.8           19.3
#> Patients with DLT (%)       3.5  6.8 34.6 25.3 29.8            7.0
#> Patients with response (%)  2.7  5.8 36.8 35.7 19.0           16.2
#> 
#> Trials stopped early: 1%
#> Average trial duration: 16
```
