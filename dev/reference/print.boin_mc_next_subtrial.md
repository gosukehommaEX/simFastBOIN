# Print the Next Subtrial of a BOIN-MC Trial

Print the Next Subtrial of a BOIN-MC Trial

## Usage

``` r
# S3 method for class 'boin_mc_next_subtrial'
print(x, ...)
```

## Arguments

- x:

  An object of class `boin_mc_next_subtrial` from
  [`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md).

- ...:

  Not used.

## Value

`x`, invisibly.

## See also

[`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md)

## Examples

``` r
n_pts <- cbind(c(3, 6, 12, 9), 0, 0)
n_tox <- cbind(c(0, 0, 1, 3), 0, 0)
n_resp <- cbind(c(0, 1, 6, 4), 0, 0)
print(boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
                            target_resp = 0.25))
#> Next subtrial (step 2): from A3B1 to A4B2
#>   combinations         : A3B1 -> A3B2 -> A4B2
#>   drug A alone         : MTD A4, OBD A3
#> 
#> DLTs / responses / patients (B0 is drug A alone)
#>        B0 B1 B2
#> A1  0/0/3  -  -
#> A2  0/1/6  -  -
#> A3 1/6/12  -  -
#> A4  3/4/9  -  -
```
