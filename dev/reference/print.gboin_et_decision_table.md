# Print the Decision Table of the gBOIN-ET Design

Print the total toxicity and efficacy scores at which the decision
changes, for every number of patients.

## Usage

``` r
# S3 method for class 'gboin_et_decision_table'
print(x, cohort_size = NULL, ...)
```

## Arguments

- x:

  An object of class `gboin_et_decision_table`, from
  [`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md).

- cohort_size:

  Integer scalar or `NULL`. When given, only the numbers of patients
  that are multiples of the cohort size are shown. Defaults to `NULL`,
  every number of patients.

- ...:

  Unused.

## Value

The object `x`, invisibly.

## See also

[`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md),
[`plot.gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.gboin_et_decision_table.md)

## Examples

``` r
tab <- gboin_et_decision_table(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 18
)
print(tab, cohort_size = 3)
#> gBOIN-ET decision table
#>   toxicity scores : 0.0, 0.5, 1.0, 1.5
#>   efficacy scores : 0.0, 1.0, 1.5
#>   lambda1 = 0.1413, lambda2 = 0.3733, eta1 = 0.5 (normalized mean scores)
#> 
#> Number of patients treated at the current dose (columns):
#>                                   3   6   9   12   15   18
#> Low toxicity if total score <=  0.5 1.0 1.5  2.5  3.0  3.5
#> High toxicity if total score >= 2.0 3.5 5.5  7.0  8.5 10.5
#> Excluded for toxicity if >=     3.5 6.0 8.0 10.0 11.5 13.5
#> High efficacy if total score >= 2.5 4.5 7.0  9.0 11.5 13.5
#> Excluded for efficacy if <=      NA  NA 0.0  1.0  2.0  3.0
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
```
