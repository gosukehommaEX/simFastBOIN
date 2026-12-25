# Print PoP Decision Boundaries

Display the decision boundaries produced by
[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md).

## Usage

``` r
# S3 method for class 'pop_boundary'
print(x, cohort_size = NULL, ...)
```

## Arguments

- x:

  An object of class `pop_boundary`.

- cohort_size:

  Integer scalar or `NULL`. When supplied, only the sample sizes that
  are multiples of `cohort_size` are shown.

- ...:

  Further arguments, currently ignored.

## Value

The object `x`, invisibly.

## See also

[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md)

## Examples

``` r
print(pop_boundary(target = 0.25, max_n = 30), cohort_size = 3)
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
```
