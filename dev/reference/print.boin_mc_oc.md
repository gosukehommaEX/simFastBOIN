# Print the Operating Characteristics of the BOIN-MC Design

Print the Operating Characteristics of the BOIN-MC Design

## Usage

``` r
# S3 method for class 'boin_mc_oc'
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

  An object of class `boin_mc_oc` from
  [`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md).

- digits:

  Integer scalar. Decimal places. Defaults to 1.

- percent:

  Logical scalar. Show the patients, DLTs and responses at each
  combination as percentages of their totals. Defaults to `FALSE`.

- kable:

  Logical scalar. Print the table with
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html). Defaults
  to `FALSE`.

- kable_format:

  Character scalar. Format passed to
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html). Defaults
  to `"pipe"`.

- ...:

  Not used.

## Value

`x`, invisibly.

## See also

[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md)

## Examples

``` r
p_true <- cbind(c(0.05, 0.15, 0.30), c(0.10, 0.30, 0.45),
                c(0.20, 0.45, 0.60))
p_resp <- cbind(c(0.10, 0.25, 0.35), c(0.25, 0.50, 0.55),
                c(0.40, 0.60, 0.65))
oc <- sim_boin_mc(target = 0.30, target_resp = 0.25, p_true = p_true,
                  p_resp = p_resp, n_cohort = 10, cohort_size = 3,
                  window = 1, resp_window = 2, accrual_rate = 3,
                  n_trials = 100, seed = 1)
print(oc)
#> BOIN-MC operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   dose levels          : 3 of drug A, 2 of drug B (B0 is drug A alone)
#>   trials               : 100
#>   cohorts per subtrial : 10 of size 3
#>   lambda1/lambda2      : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#>   windows              : 1 (DLT), 2 (response); accrual 3 per unit of time
#>   combination starts at: the OBD of drug A alone, or below it
#> 
#>                    Item Drug A   B0   B1   B2
#>       True DLT rate (%)     A1  5.0 10.0 20.0
#>                             A2 15.0 30.0 45.0
#>                             A3 30.0 45.0 60.0
#>  True response rate (%)     A1 10.0 25.0 40.0
#>                             A2 25.0 50.0 60.0
#>                             A3 35.0 55.0 65.0
#>        OBD selected (%)     A1  3.0  6.0 16.0
#>                             A2 12.0 32.0 16.0
#>                             A3 14.0  1.0  0.0
#>        Patients treated     A1  5.7  6.3  8.5
#>                             A2  9.5 11.9  7.0
#>                             A3 11.4  2.5  0.9
#>       Patients with DLT     A1  0.2  0.7  1.6
#>                             A2  1.3  3.6  2.9
#>                             A3  3.4  1.2  0.6
#>  Patients with response     A1  0.7  1.7  3.2
#>                             A2  2.4  6.0  4.3
#>                             A3  4.0  1.5  0.5
#> 
#> No OBD selected                      : 0%
#> Trials with a combination            : 100%
#> Average number of patients           : 63.6
#>   of which backfilled                : 12.2
#> Average number of subtrials          : 2.87
#> Average duration                     : 34.3
#>   with drug A alone                  : 14.2
#> 
#> True OBD (highest true utility)      : A2B1
#>   Selected as the OBD                : 32%
#>   Patients treated there             : 18.7%
#> Combinations above the target DLT    : 3 of 9
#>   Selected as the OBD                : 17%
#>   Patients treated there             : 16.3%
print(oc, percent = TRUE)
#> BOIN-MC operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   dose levels          : 3 of drug A, 2 of drug B (B0 is drug A alone)
#>   trials               : 100
#>   cohorts per subtrial : 10 of size 3
#>   lambda1/lambda2      : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#>   windows              : 1 (DLT), 2 (response); accrual 3 per unit of time
#>   combination starts at: the OBD of drug A alone, or below it
#> 
#>                        Item Drug A   B0   B1   B2
#>           True DLT rate (%)     A1  5.0 10.0 20.0
#>                                 A2 15.0 30.0 45.0
#>                                 A3 30.0 45.0 60.0
#>      True response rate (%)     A1 10.0 25.0 40.0
#>                                 A2 25.0 50.0 60.0
#>                                 A3 35.0 55.0 65.0
#>            OBD selected (%)     A1  3.0  6.0 16.0
#>                                 A2 12.0 32.0 16.0
#>                                 A3 14.0  1.0  0.0
#>        Patients treated (%)     A1  8.9  9.9 13.4
#>                                 A2 14.9 18.7 11.0
#>                                 A3 18.0  3.9  1.4
#>       Patients with DLT (%)     A1  1.6  4.3 10.1
#>                                 A2  8.7 23.1 18.9
#>                                 A3 22.0  7.5  3.9
#>  Patients with response (%)     A1  2.7  7.1 13.4
#>                                 A2  9.7 24.6 17.6
#>                                 A3 16.6  6.1  2.2
#> 
#> No OBD selected                      : 0%
#> Trials with a combination            : 100%
#> Average number of patients           : 63.6
#>   of which backfilled                : 12.2
#> Average number of subtrials          : 2.87
#> Average duration                     : 34.3
#>   with drug A alone                  : 14.2
#> 
#> True OBD (highest true utility)      : A2B1
#>   Selected as the OBD                : 32%
#>   Patients treated there             : 18.7%
#> Combinations above the target DLT    : 3 of 9
#>   Selected as the OBD                : 17%
#>   Patients treated there             : 16.3%
```
