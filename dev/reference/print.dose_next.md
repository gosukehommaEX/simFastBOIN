# Print the Dose for the Next Cohort of a Trial

Display the decision returned by the functions that give the dose of the
next cohort from the data of a running trial: the rules, the decision
and its reason, the dose for a backfill patient where the design has
one, and the data of every dose.

## Usage

``` r
# S3 method for class 'dose_next'
print(x, digits = 3, ...)
```

## Arguments

- x:

  An object of class `dose_next`, returned by
  [`bf_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md),
  [`be_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_next.md),
  [`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
  [`mab_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md),
  [`two_stage_bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md),
  [`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md),
  [`gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md),
  [`tite_gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md),
  [`tite_boin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_next.md),
  [`pkboin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_next.md),
  [`tite_pkboin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_next.md),
  [`comb_boin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_next.md),
  [`tite_comb_boin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_next.md),
  [`waterfall_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_next.md)
  or
  [`boin_etc_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_next.md).

- digits:

  Integer scalar. Number of decimals of the estimates. Defaults to 3.

- ...:

  Further arguments, currently ignored.

## Value

The object `x`, invisibly.

## Examples

``` r
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 50, 60, 70),
  tox_time  = c(NA, NA, NA, NA, 75, NA),
  resp_time = c(NA, 30, NA, 65, 80, NA)
)
x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
                     patients = patients, time = 101, n_doses = 5,
                     window = 30)
print(x)
#> BF-BOIN-ET design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   response rate   : backfill from the lowest dose with at least 0.197
#>   time            : 101
#> 
#> Decision: stay at dose 2
#>   One of the three patients at dose 2 had a DLT: the rule calls for a stay.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate        Status
#>     1        3       0    0     1    0.000      0.333       treated
#>     2        3       0    1     2    0.333      0.667 current, next
#>     3        0       0    0     0        -          -   not treated
#>     4        0       0    0     0        -          -   not treated
#>     5        0       0    0     0        -          -   not treated
```
