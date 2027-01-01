# Random Dose-Toxicity Scenarios

Generate many dose-toxicity scenarios at random, to compare designs on
average over scenarios that nobody has selected by hand. The dose level
of the maximum tolerated dose (MTD) is spread evenly over the doses, and
the DLT probabilities are drawn around it. The result goes to
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md).

## Usage

``` r
random_tox_scenarios(
  n_scenarios,
  n_doses,
  target,
  method = c("uniform", "probit"),
  mtd = NULL,
  balanced = TRUE,
  max_distance = NULL,
  step_range = NULL,
  mean_step = 0.1,
  mu = NULL,
  sigma = c(0.05, 0.35),
  seed = 123
)
```

## Arguments

- n_scenarios:

  Integer scalar. Number of scenarios.

- n_doses:

  Integer scalar. Number of doses, at least 2.

- target:

  Numeric scalar. Target DLT probability. The MTD is the dose whose DLT
  probability is closest to it.

- method:

  Character scalar. `"uniform"` (the default) is the pseudo-uniform
  algorithm of Clertant and O'Quigley (2017) and `"probit"` the
  algorithm of Paoletti and colleagues (2004) in the form of Liu and
  Yuan (2015); see the details.

- mtd:

  Integer vector. The dose levels at which the MTD can lie. Defaults to
  `NULL`, all doses.

- balanced:

  Logical scalar. With `TRUE` (the default) the levels in `mtd` take
  turns, so that their numbers of scenarios differ by one at most. With
  `FALSE` the level is drawn at random for every scenario, as the
  articles describe it. The averages estimate the same quantities, with
  a smaller error when `balanced` is `TRUE`.

- max_distance:

  Numeric scalar or `NULL`. Only with `method = "uniform"`: the largest
  distance between the target and the DLT probability of the MTD.
  Defaults to `NULL`, no limit.

- step_range:

  Numeric vector of length two or `NULL`. Only with
  `method = "uniform"`: limits of the differences in DLT probability
  between the MTD and the doses next to it. Defaults to `NULL`, no
  limits.

- mean_step:

  Numeric scalar. Only with `method = "probit"`: the average difference
  in DLT probability between the MTD and each of the doses next to it.
  Defaults to 0.10, and cannot exceed the target. When it is close to
  the target, the DLT probabilities of the doses below the MTD are
  almost 0, so that a target near 0.10 needs a smaller value. It is not
  used when `mu` is given.

- mu:

  Numeric vector of length two or `NULL`. Only with `method = "probit"`:
  the means of the normal variates for the doses below and above the
  MTD. Defaults to `NULL`, the means that give `mean_step`.

- sigma:

  Numeric vector of length two. Only with `method = "probit"`: the
  standard deviations of the errors of the MTD and of the other doses on
  the probit scale. Defaults to `c(0.05, 0.35)`, the values of Liu and
  Yuan (2015).

- seed:

  Integer scalar or `NULL`. Random seed; the state of the random number
  generator is restored on exit. Defaults to 123. Use `NULL` to continue
  the current random number stream.

## Value

An object of class `random_scenarios`, a list with `p_true`, a matrix of
DLT probabilities with one row per scenario and one column per dose,
`mtd`, the level of the MTD of every scenario, and the settings. It has
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods, and
[`as.list()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/as.list.random_scenarios.md)
turns scenarios into the list that the `_multi` functions and
[`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
take.

## Details

With `method = "uniform"`, a scenario with \\J\\ doses and the MTD at
level \\k\\ is made in two steps:

1.  Draw \\M\\ from a Beta(max(\\J - k\\, 0.5), 1) distribution and set
    the upper bound \\B = \phi + (1 - \phi) M\\, where \\\phi\\ is the
    target.

2.  Draw \\J\\ DLT probabilities from the uniform distribution on (0,
    \\B\\) and sort them, until level \\k\\ is the MTD.

Zhou and colleagues (2021) and Fu and colleagues (2025) describe the
algorithm in this form. The DLT probability of the MTD can be far from
the target. Zhou and colleagues (2021) therefore asked for a value
within 0.05 of the target that differs from those of the next doses by
0.05 to 0.30, which is `max_distance = 0.05` and
`step_range = c(0.05, 0.30)`. The program of Fu and colleagues (2025)
uses the first condition. With `max_distance` alone, step 2 is repeated
until the condition holds, as in this program. With `step_range`, both
steps are repeated until all conditions hold, because no scenario may
exist for a given \\B\\.

With `method = "probit"`, the DLT probability of the MTD is \\\Phi(z)\\
with a normal variate \\z\\ around the normal quantile of the target.
Every other dose lies a squared normal variate away from its neighbor on
the same scale, and the MTD stays the dose closest to the target. Unless
`mu` is given, the means of these variates are chosen so that the steps
to the doses next to the MTD, below and above it, both have the average
size `mean_step`. Liu and Yuan (2015) used average differences around
the target of 0.07, 0.10 and 0.15 and give neither the means nor an
exact definition of this average.

## References

Clertant, M. and O'Quigley, J. (2017). Semiparametric dose finding
methods. Journal of the Royal Statistical Society: Series B, 79,
1487-1508. [doi:10.1111/rssb.12229](https://doi.org/10.1111/rssb.12229)

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

Liu, S. and Yuan, Y. (2015). Bayesian optimal interval designs for phase
I clinical trials. Journal of the Royal Statistical Society: Series C,
64, 507-523.
[doi:10.1111/rssc.12089](https://doi.org/10.1111/rssc.12089)

Paoletti, X., O'Quigley, J. and Maccario, J. (2004). Design efficiency
in dose finding studies. Computational Statistics and Data Analysis, 45,
197-214.
[doi:10.1016/S0167-9473(02)00323-7](https://doi.org/10.1016/S0167-9473%2802%2900323-7)

Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
Incorporating historical information to improve phase I clinical trials.
Pharmaceutical Statistics, 20, 1017-1034.
[doi:10.1002/pst.2121](https://doi.org/10.1002/pst.2121)

## See also

[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md),
[`plot.random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.random_scenarios.md)

## Examples

``` r
scenarios <- random_tox_scenarios(n_scenarios = 1000, n_doses = 5,
                                  target = 0.30)
scenarios
#> 1,000 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> 
#> Average DLT probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> MTD at dose 1       200 0.30 0.49 0.57 0.66 0.75
#> MTD at dose 2       200 0.12 0.29 0.48 0.58 0.70
#> MTD at dose 3       200 0.08 0.17 0.30 0.50 0.62
#> MTD at dose 4       200 0.06 0.13 0.19 0.30 0.48
#> MTD at dose 5       200 0.05 0.10 0.16 0.20 0.29

# Clearer differences between the doses
random_tox_scenarios(n_scenarios = 1000, n_doses = 5, target = 0.30,
                     max_distance = 0.05, step_range = c(0.05, 0.30))
#> 1,000 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> 
#> Average DLT probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> MTD at dose 1       200 0.30 0.43 0.54 0.64 0.75
#> MTD at dose 2       200 0.13 0.30 0.45 0.57 0.68
#> MTD at dose 3       200 0.08 0.16 0.30 0.44 0.59
#> MTD at dose 4       200 0.06 0.13 0.19 0.30 0.46
#> MTD at dose 5       200 0.05 0.10 0.15 0.20 0.30
```
