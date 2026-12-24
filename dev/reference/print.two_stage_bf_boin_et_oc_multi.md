# Print Two-Stage BF-BOIN-ET Operating Characteristics Across Scenarios

Display the table produced by
[`sim_two_stage_bf_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et_multi.md),
with ten rows per scenario.

## Usage

``` r
# S3 method for class 'two_stage_bf_boin_et_oc_multi'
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

  An object of class `two_stage_bf_boin_et_oc_multi`.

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
scenarios <- list(
  "Scenario 1" = list(p_true = c(0.02, 0.05, 0.07, 0.10, 0.15),
                      p_resp = c(0.05, 0.08, 0.15, 0.30, 0.45)),
  "Scenario 7" = list(p_true = c(0.10, 0.15, 0.25, 0.35, 0.45),
                      p_resp = c(0.25, 0.45, 0.35, 0.30, 0.25))
)
res <- sim_two_stage_bf_boin_et_multi(
  target = 0.30, target_resp = 0.25, scenarios = scenarios,
  boundary = boundary, window = 1, accrual_rate = 3, n_trials = 100,
  seed = 1
)
print(res, digits = 2)
#> Two-stage BF-BOIN-ET operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials each          : 100
#>   Stage 1              : 36 patients in cohorts of 3, 12 per dose with backfill
#>   backfill dose        : highest utility
#>   Stage 2              : 2 doses, looks at 18/24/30/36 patients
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>    Scenario                          Item   DL1   DL2   DL3   DL4   DL5
#>  Scenario 1             True DLT rate (%)  2.00  5.00  7.00 10.00 15.00
#>                    True response rate (%)  5.00  8.00 15.00 30.00 45.00
#>                          OBD selected (%)  0.00  0.00  1.00 22.00 72.00
#>             OBD with efficacy claimed (%)  0.00  0.00  1.00 21.00 72.00
#>                          Patients treated  5.15  5.53  8.15 15.10 18.72
#>                       Patients in Stage 1  4.06  4.62  5.97  7.67 11.16
#>                       Patients backfilled  0.70  0.96  1.82  3.67  1.83
#>                       Patients in Stage 2  1.09  0.91  2.18  7.43  7.56
#>                         Patients with DLT  0.13  0.33  0.69  1.59  2.75
#>                    Patients with response  0.22  0.39  1.30  4.76  8.45
#>  Scenario 7             True DLT rate (%) 10.00 15.00 25.00 35.00 45.00
#>                    True response rate (%) 25.00 45.00 35.00 30.00 25.00
#>                          OBD selected (%) 22.00 55.00 14.00  1.00  0.00
#>             OBD with efficacy claimed (%) 20.00 55.00 14.00  1.00  0.00
#>                          Patients treated 13.99 15.87 12.85  7.98  3.33
#>                       Patients in Stage 1  8.62 10.16  8.90  5.55  2.48
#>                       Patients backfilled  3.95  5.00  2.42  0.75  0.09
#>                       Patients in Stage 2  5.37  5.71  3.95  2.43  0.85
#>                         Patients with DLT  1.46  2.38  3.16  2.67  1.34
#>                    Patients with response  3.82  7.21  4.35  2.28  0.78
#>  Total / No OBD
#>                
#>                
#>            5.00
#>                
#>           52.65
#>           33.48
#>            8.98
#>           19.17
#>            5.49
#>           15.12
#>                
#>                
#>            8.00
#>                
#>           54.02
#>           35.71
#>           12.21
#>           18.31
#>           11.01
#>           18.44
```
