# Decision Table for the PoP Design

Build the lookup table that maps a pair of DLT and patient counts at the
current dose to the decision of the posterior predictive (PoP) design of
Fu, Zhou and Lee (2025).

## Usage

``` r
pop_decision_table(
  target,
  max_n,
  cutoff_transition = 2.5,
  cutoff_exclusion = 5/24
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.25.

- max_n:

  Integer scalar. Largest number of patients treated at a single dose.

- cutoff_transition:

  Numeric scalar. The dose changes when the predictive Bayes factor
  falls below this value. Defaults to 2.5, the value of the article. See
  [`pop_cutoff`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_cutoff.md).

- cutoff_exclusion:

  Numeric scalar. Doses are excluded when the predictive Bayes factor
  falls below this value. Defaults to 5 / 24, the value of the article.
  With 0 no dose is excluded.

## Value

An object of class `pop_decision_table`, which is a character matrix
with `max_n + 1` rows, labeled by the number of DLTs from 0 to `max_n`,
and `max_n` columns, labeled by the number of patients from 1 to
`max_n`. Entries are `"E"` to escalate, `"S"` to stay, `"D"` to
de-escalate, `"EE"` to escalate and exclude the dose together with all
lower doses, and `"DE"` to de-escalate and exclude the dose together
with all higher doses. Combinations with more DLTs than patients are
`NA`. The object has `print` and `plot` methods; subsetting it returns a
plain matrix.

## Details

The table is derived from
[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md)
and therefore agrees with the decisions taken by the simulation engine.
The dose does not change when the next dose in the direction of the
decision does not exist or has been excluded.

## References

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

## See also

[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md),
[`plot.pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.pop_decision_table.md),
[`boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md)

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

# One DLT out of three patients: stay
decisions["1", "3"]
#> [1] "S"
```
