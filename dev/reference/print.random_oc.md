# Print the Results over Many Scenarios

Print the averages of the operating characteristics over the scenarios
of
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
for all scenarios and by the position of the correct dose.

## Usage

``` r
# S3 method for class 'random_oc'
print(x, digits = 1, ...)
```

## Arguments

- x:

  An object of class `random_oc`.

- digits:

  Integer scalar. Number of decimals. Defaults to 1.

- ...:

  Further arguments, currently ignored.

## Value

`x`, invisibly.

## See also

[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
[`plot.random_oc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.random_oc.md)

## Examples

``` r
scenarios <- random_tox_scenarios(n_scenarios = 1000, n_doses = 5,
                                  target = 0.30)
x <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
                          n_cohort = 10, cohort_size = 3)
print(x, digits = 2)
#> BOIN over 1,000 scenarios, 1 trial each
#> Correct: the true MTD; overdose: true DLT probability above 0.3
#> 
#>                  Scenarios Correct (%) Pts at correct (%) Overdose sel. (%)
#> All scenarios        1,000       51.70              37.91             33.40
#>   standard error                 1.574              0.668             1.472
#> MTD at dose 1          200       59.00              65.56             45.50
#> MTD at dose 2          200       53.00              44.15             39.50
#> MTD at dose 3          200       45.00              34.15             27.50
#> MTD at dose 4          200       45.50              25.10             32.00
#> MTD at dose 5          200       56.00              28.64             22.50
#>                  Pts at overdose (%) No selection (%) Patients
#> All scenarios                  32.34             5.00    27.19
#>   standard error               0.875            0.639    0.146
#> MTD at dose 1                  66.69            21.50    21.21
#> MTD at dose 2                  41.79             1.00    27.42
#> MTD at dose 3                  27.95             2.00    28.34
#> MTD at dose 4                  23.16             0.50    29.34
#> MTD at dose 5                  12.30             0.00    29.64
```
