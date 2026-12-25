# Print the Decision Table of the TITE-BOIN-ET and TITE-gBOIN-ET Designs

Print the effective sample sizes at which the decision changes for every
number of events, or total score, of the two outcomes.

## Usage

``` r
# S3 method for class 'tite_boin_et_decision_table'
print(x, digits = 2, ...)
```

## Arguments

- x:

  An object of class `tite_boin_et_decision_table`, from
  [`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md).

- digits:

  Integer scalar. Number of decimals of the effective sample sizes.
  Lower limits are rounded up and upper limits down, so that a value
  within a printed limit is also within the exact one. Defaults to 2.

- ...:

  Unused.

## Value

The object `x`, invisibly.

## See also

[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md),
[`plot.tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.tite_boin_et_decision_table.md)

## Examples

``` r
tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                   max_n = 12)
print(tab, digits = 3)
#> TITE-BOIN-ET decision table, up to 12 patients at a dose
#>   lambda1 = 0.14, lambda2 = 0.35, eta1 = 0.48
#> 
#> Toxicity
#>  DLTs Low toxicity High toxicity Excluded
#>     0       always             -        -
#>     1 ESS >= 7.143  ESS <= 2.857        -
#>     2            -  ESS <= 5.714   n <= 2
#>     3            -  ESS <= 8.571   n <= 4
#>     4            - ESS <= 11.428   n <= 6
#>     5            -        always   n <= 9
#>     6            -        always  n <= 11
#>     7            -        always  n <= 12
#> 
#> Efficacy
#>  Responses High efficacy Excluded
#>          0             -  n >= 10
#>          1   ESS < 2.083        -
#>          2   ESS < 4.166        -
#>          3   ESS < 6.250        -
#>          4   ESS < 8.333        -
#>          5  ESS < 10.416        -
#>          6        always        -
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
#> ESS = patients with a completed assessment plus the follow-up of the pending
#> patients divided by the window; n = patients treated
```
