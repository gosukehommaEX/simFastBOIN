# Print a PoP Decision Table

Display the decision table produced by
[`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md),
optionally restricted to the sample sizes reached at the end of a
cohort.

## Usage

``` r
# S3 method for class 'pop_decision_table'
print(x, cohort_size = NULL, ...)
```

## Arguments

- x:

  An object of class `pop_decision_table`.

- cohort_size:

  Integer scalar or `NULL`. When supplied, only the sample sizes that
  are multiples of `cohort_size` are shown.

- ...:

  Further arguments, currently ignored.

## Value

The object `x`, invisibly.

## See also

[`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md),
[`plot.pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.pop_decision_table.md)

## Examples

``` r
decisions <- pop_decision_table(target = 0.25, max_n = 18)
print(decisions, cohort_size = 3)
#>     Patients
#> DLTs 3  6  9  12 15 18
#>   0  E  E  E  E  EE EE
#>   1  S  S  E  E  E  E 
#>   2  D  S  S  E  E  E 
#>   3  DE D  D  S  S  E 
#>   4     D  D  D  S  S 
#>   5     DE D  D  D  S 
#>   6     DE DE D  D  D 
#>   7        DE DE D  D 
#>   8        DE DE DE D 
#>   9        DE DE DE DE
#>   10          DE DE DE
#>   11          DE DE DE
#>   12          DE DE DE
#>   13             DE DE
#>   14             DE DE
#>   15             DE DE
#>   16                DE
#>   17                DE
#>   18                DE
#> 
#> E = escalate, S = stay, D = de-escalate,
#> EE = escalate and exclude this dose and below,
#> DE = de-escalate and exclude this dose and above
```
