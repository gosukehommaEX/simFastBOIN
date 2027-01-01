# Print Random Scenarios

Print how many scenarios
[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
or
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
generated, and the average DLT and response probabilities of the doses
by the level of the MTD or the OBD.

## Usage

``` r
# S3 method for class 'random_scenarios'
print(x, digits = 2, ...)
```

## Arguments

- x:

  An object of class `random_scenarios`.

- digits:

  Integer scalar. Number of decimals. Defaults to 2.

- ...:

  Further arguments, currently ignored.

## Value

`x`, invisibly.

## See also

[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)

## Examples

``` r
print(random_tox_scenarios(n_scenarios = 100, n_doses = 5, target = 0.30),
      digits = 3)
#> 100 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> 
#> Average DLT probabilities
#>               Scenarios   DL1   DL2   DL3   DL4   DL5
#> MTD at dose 1        20 0.289 0.478 0.573 0.677 0.756
#> MTD at dose 2        20 0.112 0.273 0.485 0.577 0.682
#> MTD at dose 3        20 0.100 0.172 0.306 0.488 0.588
#> MTD at dose 4        20 0.051 0.106 0.168 0.293 0.470
#> MTD at dose 5        20 0.054 0.099 0.147 0.205 0.279
```
