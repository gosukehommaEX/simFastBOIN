# Print the Operating Characteristics of the BOIN-MC Design Across Scenarios

Print the Operating Characteristics of the BOIN-MC Design Across
Scenarios

## Usage

``` r
# S3 method for class 'boin_mc_oc_multi'
print(x, digits = 1, kable = FALSE, kable_format = "pipe", ...)
```

## Arguments

- x:

  An object of class `boin_mc_oc_multi` from
  [`sim_boin_mc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md).

- digits:

  Integer scalar. Decimal places. Defaults to 1.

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

[`sim_boin_mc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md)

## Examples

``` r
p_resp <- cbind(c(0.10, 0.25, 0.35), c(0.25, 0.50, 0.55),
                c(0.40, 0.60, 0.65))
scenarios <- list(
  Safe = list(p_true = cbind(c(0.02, 0.05, 0.10), c(0.05, 0.10, 0.20),
                             c(0.08, 0.15, 0.30)), p_resp = p_resp),
  Toxic = list(p_true = cbind(c(0.15, 0.30, 0.45), c(0.30, 0.45, 0.60),
                              c(0.45, 0.60, 0.70)), p_resp = p_resp)
)
res <- sim_boin_mc_multi(target = 0.30, target_resp = 0.25,
                         scenarios = scenarios, n_cohort = 10,
                         cohort_size = 3, window = 1, resp_window = 2,
                         accrual_rate = 3, n_trials = 100, seed = 1)
print(res)
#> BOIN-MC operating characteristics across 2 scenarios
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
#>  Scenario   True OBD OBD selected (%) Patients at OBD (%) No OBD (%)
#>      Safe       A2B2               35                16.9          0
#>     Toxic A2B0, A1B1               49                45.9          7
#>  Above limit selected (%) Patients above limit (%) Patients DLTs Responses
#>                         0                      0.0     70.8 10.1      32.3
#>                        26                     34.9     43.2 13.9      12.3
#>  Duration
#>      34.9
#>      25.8
```
