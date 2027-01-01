# Turn Random Scenarios into a List of Scenarios

Give scenarios of
[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
or
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
the form that the `_multi` simulation functions and
[`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
take, for example to look at some of them one by one.

## Usage

``` r
# S3 method for class 'random_scenarios'
as.list(x, which = seq_len(x$n_scenarios), ...)
```

## Arguments

- x:

  An object of class `random_scenarios`.

- which:

  Integer vector. The numbers of the scenarios wanted. Defaults to all.

- ...:

  Further arguments, currently ignored.

## Value

A list with one element per scenario, named "Scenario 1" and so on, each
a list with `p_true` and, when the scenarios have them, `p_resp`.

## See also

[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)

## Examples

``` r
scenarios <- random_tox_scenarios(n_scenarios = 100, n_doses = 5,
                                  target = 0.30)
oc_scenarios(as.list(scenarios, which = 1:3), target = 0.30)
#> True scenarios: 3 scenario(s), 5 doses 
#> True MTD: DLT probability closest to 0.3 
#> 
#> Scenario 1
#>             1    2    3    4    5
#> p_true   0.33 0.40 0.63 0.77 0.81
#> true MTD    *                    
#> 
#> Scenario 2
#>             1    2    3    4    5
#> p_true   0.00 0.11 0.71 0.77 0.79
#> true MTD         *               
#> 
#> Scenario 3
#>             1    2    3    4    5
#> p_true   0.01 0.05 0.55 0.68 0.73
#> true MTD              *          
```
