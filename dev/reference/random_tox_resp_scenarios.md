# Random Dose-Toxicity and Dose-Response Scenarios

Generate many scenarios with DLT and response probabilities at random,
with the algorithm of Takeda and colleagues (2025), to compare designs
that select an optimal biological dose (OBD). The result goes to
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md).

## Usage

``` r
random_tox_resp_scenarios(
  n_scenarios,
  n_doses,
  target,
  target_resp = NULL,
  obd = NULL,
  balanced = TRUE,
  tox_limit = NULL,
  resp_limit = NULL,
  psi00 = 40,
  psi11 = 60,
  plateau = 0.5,
  seed = 123
)
```

## Arguments

- n_scenarios, n_doses, balanced, seed:

  As in
  [`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md);
  `balanced` refers to the level of the OBD.

- target:

  Numeric scalar. Target DLT probability. The MTD is the dose whose DLT
  probability is closest to it.

- target_resp:

  Numeric scalar. Minimum acceptable response probability, which gives
  the default of `resp_limit`. It is not used when `resp_limit` is
  given.

- obd:

  Integer vector. The dose levels at which the OBD can lie. Defaults to
  `NULL`, all doses.

- tox_limit:

  Numeric scalar or `NULL`. The DLT probability of the OBD is below this
  limit. Defaults to `NULL`, the upper boundary of the DLT rate of
  [`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
  0.359 for a target of 0.30.

- resp_limit:

  Numeric scalar or `NULL`. The response probability of the OBD is above
  this limit plus 0.05. Defaults to `NULL`, the boundary of the response
  rate of
  [`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
  0.197 for `target_resp = 0.25`.

- psi00, psi11:

  Numeric scalars. Utilities of a patient with neither a DLT nor a
  response and with both, on the scale where a response without a DLT
  scores 100 and a DLT without a response scores 0. Default to 40 and
  60.

- plateau:

  Numeric scalar. Probability of drawing response probabilities that
  stay constant above the OBD. Otherwise they increase up to a dose that
  is drawn from the OBD and the higher doses, and decrease after it.
  Defaults to 0.5, the value of the article. Drawn scenarios that do not
  meet the conditions in the details are dropped, more often those of
  the second kind, so that the share of constant ones among the
  scenarios returned is larger, about two thirds with the default
  settings.

## Value

An object of class `random_scenarios` as in
[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
with the matrix `p_resp` of response probabilities and the levels `obd`
of the OBD in addition.

## Details

A scenario with \\J\\ doses and the OBD at level \\k\\ is made in these
steps, with the target \\\phi\\ (Section 3.3 of the article):

1.  Draw the level of the MTD from \\k\\, ..., \\J\\ with equal
    probabilities.

2.  Set the upper bound of the DLT probabilities. When \\m\\ doses lie
    above the MTD, it is the largest of \\m\\ uniform variates on
    (\\\phi\\, 1), but at least \\\phi + 0.1\\. When the MTD is the
    highest dose, it is \\\phi + (1 - \phi) Q\\ with \\Q\\ from a
    Beta(0.5, 1) distribution.

3.  Draw sorted uniform DLT probabilities below the bound until the MTD
    is at the level of step 1.

4.  Draw the upper bound of the response probabilities from the uniform
    distribution on (`resp_limit` + 0.1, 1) and the response
    probabilities below it, with or without a plateau.

5.  Keep the scenario if the OBD has a higher utility than every other
    dose, a DLT probability below `tox_limit` and a response probability
    above `resp_limit` + 0.05. Otherwise start again with step 1.

The utility is that of
[`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
for independent outcomes (`resp_cor = 0`). Takeda and colleagues (2025)
used the same number of scenarios for every level of the OBD.

## References

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. Pharmaceutical Statistics, 24, e2470.
[doi:10.1002/pst.2470](https://doi.org/10.1002/pst.2470)

## See also

[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
[`plot.random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.random_scenarios.md)

## Examples

``` r
scenarios <- random_tox_resp_scenarios(n_scenarios = 1000, n_doses = 5,
                                       target = 0.30, target_resp = 0.25)
scenarios
#> 1,000 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> OBD: DLT probability below 0.359 and response probability above 0.247 
#> 
#> Average DLT probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> OBD at dose 1       200 0.09 0.22 0.32 0.45 0.58
#> OBD at dose 2       200 0.07 0.14 0.26 0.36 0.48
#> OBD at dose 3       200 0.07 0.13 0.20 0.32 0.47
#> OBD at dose 4       200 0.05 0.12 0.18 0.23 0.37
#> OBD at dose 5       200 0.06 0.11 0.16 0.21 0.27
#> 
#> Average response probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> OBD at dose 1       200 0.52 0.50 0.46 0.43 0.39
#> OBD at dose 2       200 0.23 0.52 0.49 0.46 0.41
#> OBD at dose 3       200 0.17 0.33 0.55 0.52 0.45
#> OBD at dose 4       200 0.11 0.25 0.38 0.56 0.49
#> OBD at dose 5       200 0.11 0.21 0.32 0.44 0.60
```
