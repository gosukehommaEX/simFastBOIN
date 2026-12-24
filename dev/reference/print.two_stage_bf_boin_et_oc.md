# Print the Operating Characteristics of the Two-Stage BF-BOIN-ET Design

Display the summary produced by
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)
as a table with one column per dose.

## Usage

``` r
# S3 method for class 'two_stage_bf_boin_et_oc'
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

  An object of class `two_stage_bf_boin_et_oc`.

- digits:

  Integer scalar. Number of decimal places. Defaults to 1.

- percent:

  Logical scalar. Express the average numbers of patients, DLTs and
  responses at each dose as percentages of the trial totals. Defaults to
  `FALSE`.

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
boundary <- two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
  looks = c(18, 24, 30, 36)
)
oc <- sim_two_stage_bf_boin_et(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
  p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
  boundary = boundary, window = 1, accrual_rate = 3,
  n_trials = 200, seed = 1
)
print(oc, digits = 2)
#> Two-stage BF-BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 200
#>   Stage 1              : 36 patients in cohorts of 3, 12 per dose with backfill
#>   backfill dose        : highest utility
#>   Stage 2              : 2 doses, looks at 18/24/30/36 patients
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>                                 DL1   DL2   DL3   DL4   DL5 Total / No OBD
#> True DLT rate (%)              3.00  6.00 10.00 30.00 45.00               
#> True response rate (%)        10.00 20.00 40.00 45.00 50.00               
#> OBD selected (%)               0.00  4.00 67.50 22.00  2.50           4.00
#> OBD with efficacy claimed (%)  0.00  3.00 65.00 21.00  2.00               
#> Patients treated               5.51  9.66 18.11 17.77  6.34          57.40
#> Patients in Stage 1            4.62  6.62 10.37 10.12  5.04          36.76
#> Patients backfilled            1.35  2.92  4.90  1.82  0.23          11.23
#> Patients in Stage 2            0.90  3.04  7.74  7.66  1.30          20.64
#> Patients with DLT              0.14  0.51  1.81  5.44  2.83          10.74
#> Patients with response         0.47  1.88  7.32  7.68  3.17          20.52
#> 
#> Trials without Stage 2                : 0%
#> Trials stopped for futility           : 4%
#> Trials stopped for efficacy           : 87%
#> Average duration (Stage 1 + Stage 2)  : 23.92 (15.97 + 7.95)
print(oc, percent = TRUE)
#> Two-stage BF-BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 200
#>   Stage 1              : 36 patients in cohorts of 3, 12 per dose with backfill
#>   backfill dose        : highest utility
#>   Stage 2              : 2 doses, looks at 18/24/30/36 patients
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>                                DL1  DL2  DL3  DL4  DL5 Total / No OBD
#> True DLT rate (%)              3.0  6.0 10.0 30.0 45.0               
#> True response rate (%)        10.0 20.0 40.0 45.0 50.0               
#> OBD selected (%)               0.0  4.0 67.5 22.0  2.5            4.0
#> OBD with efficacy claimed (%)  0.0  3.0 65.0 21.0  2.0               
#> Patients treated (%)           9.6 16.8 31.6 31.0 11.1           57.4
#> Patients in Stage 1 (%)       12.6 18.0 28.2 27.5 13.7           36.8
#> Patients backfilled (%)       12.0 26.0 43.7 16.3  2.1           11.2
#> Patients in Stage 2 (%)        4.3 14.7 37.5 37.1  6.3           20.6
#> Patients with DLT (%)          1.4  4.8 16.9 50.7 26.3           10.7
#> Patients with response (%)     2.3  9.2 35.7 37.4 15.5           20.5
#> 
#> Trials without Stage 2                : 0%
#> Trials stopped for futility           : 4%
#> Trials stopped for efficacy           : 87%
#> Average duration (Stage 1 + Stage 2)  : 23.9 (16 + 8)
```
