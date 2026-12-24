# Print the Decision Boundaries of the gBOIN Design

Print the total toxicity scores that lead to escalation, de-escalation
and elimination for every number of patients.

## Usage

``` r
# S3 method for class 'gboin_boundary'
print(x, cohort_size = NULL, ...)
```

## Arguments

- x:

  An object of class `gboin_boundary`, from
  [`gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md).

- cohort_size:

  Integer scalar or `NULL`. When given, only the numbers of patients
  that are multiples of the cohort size are shown. Defaults to `NULL`,
  every number of patients.

- ...:

  Unused.

## Value

The object `x`, invisibly.

## See also

[`gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md),
[`plot.gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.gboin_boundary.md)

## Examples

``` r
bd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
                     max_n = 30)
print(bd, cohort_size = 3)
#> gBOIN decision boundaries
#>   scores                       : 0.0, 0.5, 1.0, 1.5
#>   target mean score            : 0.47 (normalized 0.3133)
#>   lambda_e / lambda_d          : 0.2471 / 0.3746 (normalized)
#>   cutoff_eli                   : 0.95
#> 
#> Number of patients treated at the current dose (columns):
#>                                 3   6   9   12   15   18   21   24   27   30
#> Escalate if total score <=    1.0 2.0 3.0  4.0  5.5  6.5  7.5  8.5 10.0 11.0
#> De-escalate if total score >= 2.0 3.5 5.5  7.0  8.5 10.5 12.0 13.5 15.5 17.0
#> Eliminate if total score >=   3.5 6.0 8.0 10.0 11.5 13.5 15.5 17.0 19.0 20.5
```
