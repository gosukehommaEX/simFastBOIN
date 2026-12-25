# Decision Boundaries of the PoP Design

Compute the numbers of DLTs that lead to dose escalation, to dose
de-escalation and to the exclusion of doses in the posterior predictive
(PoP) design of Fu, Zhou and Lee (2025), for every number of patients
treated at the current dose.

## Usage

``` r
pop_boundary(target, max_n, cutoff_transition = 2.5, cutoff_exclusion = 5/24)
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

An object of class `pop_boundary`, which is a list with components

- n:

  Numbers of patients, from 1 to `max_n`.

- b_esc:

  Escalate when the number of DLTs is at most this value.

- b_deesc:

  De-escalate when the number of DLTs is at least this value.

- b_low:

  Exclude the current dose and all lower doses as subtherapeutic when
  the number of DLTs is at most this value.

- b_elim:

  Exclude the current dose and all higher doses as too toxic when the
  number of DLTs is at least this value.

- target, cutoff_transition, cutoff_exclusion:

  The inputs.

A boundary is `NA` where no number of DLTs leads to the decision.

## Details

With \\y\\ DLTs among \\n\\ patients the predictive Bayes factor is
\$\$e \left\\\frac{\phi (n + 2)}{y + 1}\right\\^{y} \left\\\frac{(1 -
\phi) (n + 2)}{n - y + 1}\right\\^{n - y},\$\$ where \\\phi\\ is the
target. It is close to \\e\\ when the DLT rate is close to the target
and falls toward 0 as the rate moves away from it. Below
`cutoff_transition` the dose is raised if \\y \< \phi n\\ and lowered if
\\y \> \phi n\\. Below `cutoff_exclusion` the current dose is also
excluded, with all lower doses in the first case and with all higher
doses in the second.

Unlike the boundaries of
[`boin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md),
those of the PoP design are not a fixed interval for the DLT rate: the
interval becomes narrower as patients are treated at the dose.

## References

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

## See also

[`pop_cutoff`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_cutoff.md),
[`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md),
[`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md)

## Examples

``` r
# Table 1 of Fu, Zhou and Lee (2025)
bound <- pop_boundary(target = 0.25, max_n = 30)
print(bound, cohort_size = 3)
#> PoP decision boundaries
#>   target DLT rate   : 0.25
#>   cutoff transition : 2.5
#>   cutoff exclusion  : 0.2083
#> 
#>                                                                         
#> Number of patients treated                  3  6  9 12 15 18 21 24 27 30
#> Escalate if # of DLT <=                     0  0  1  2  2  3  4  4  5  6
#> De-escalate if # of DLT >=                  2  3  3  4  5  6  7  7  8  9
#> Exclude this dose and below if # of DLT <= NA NA NA NA  0  0  1  1  2  2
#> Exclude this dose and above if # of DLT >=  3  5  6  7  8  9 11 12 13 14

as.data.frame(bound)[1:6, ]
#>   n_pts escalate_if_dlt_leq deescalate_if_dlt_geq exclude_below_if_dlt_leq
#> 1     1                  NA                     1                       NA
#> 2     2                  NA                     1                       NA
#> 3     3                   0                     2                       NA
#> 4     4                   0                     2                       NA
#> 5     5                   0                     2                       NA
#> 6     6                   0                     3                       NA
#>   exclude_above_if_dlt_geq
#> 1                       NA
#> 2                       NA
#> 3                        3
#> 4                        4
#> 5                        4
#> 6                        5
```
