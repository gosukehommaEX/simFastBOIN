# Print the Stopping Boundaries of Stage 2

Print the boundaries found by
[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md)
and their type I error rate and power.

## Usage

``` r
# S3 method for class 'two_stage_boundary'
print(x, digits = 3, ...)
```

## Arguments

- x:

  An object of class `two_stage_boundary`.

- digits:

  Integer scalar. Number of decimal places of the probabilities.
  Defaults to 3.

- ...:

  Unused.

## Value

The object `x`, invisibly.

## Details

A boundary that no number of patients can reach is printed as `NA`.

## See also

[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md),
[`plot.two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.two_stage_boundary.md)

## Examples

``` r
bd <- two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
  looks = c(18, 24, 30, 36)
)
print(bd, digits = 4)
#> Futility and efficacy boundaries of Stage 2
#>   response / DLT rate, null        : 0.25 / 0.4
#>   response / DLT rate, alternative : 0.5 / 0.2
#>   lambda / gamma / eta             : 0.63 / 0.86 / 1.51
#>   type I error rate / power        : 0.0986 / 0.9785
#>   expected patients, null / alt.   : 23.5 / 21
#> 
#> Number of patients at the dose (columns):
#>                               18 24 30 36
#> futility if # of responses <=  3  5  7 10
#>   or # of DLTs >=              9 11 12 14
#> efficacy if # of responses >=  7  9 10 11
#>   and # of DLTs <=             4  7 10 13
```
