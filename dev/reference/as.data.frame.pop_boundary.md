# Convert PoP Decision Boundaries to a Data Frame

Return the decision boundaries of
[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md)
as a data frame with one row for each number of patients.

## Usage

``` r
# S3 method for class 'pop_boundary'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- x:

  An object of class `pop_boundary`.

- row.names, optional, ...:

  Arguments of the generic function, currently ignored.

## Value

A data frame with the columns `n_pts`, `escalate_if_dlt_leq`,
`deescalate_if_dlt_geq`, `exclude_below_if_dlt_leq` and
`exclude_above_if_dlt_geq`.

## See also

[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md)

## Examples

``` r
as.data.frame(pop_boundary(target = 0.25, max_n = 6))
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
