# Difference Between Designs with Its Monte Carlo Error

Estimate how much the operating characteristics of designs differ from
those of a reference design, with the Monte Carlo standard error of the
difference. When the designs were simulated with `paired = TRUE` and the
same seed, their trials treat the same simulated patients, and the
difference is estimated far more precisely than from independent trials,
as shown by Sweeting et al. (2025). The result has
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

## Usage

``` r
oc_difference(
  ...,
  truth,
  reference = 1,
  overdose_cutoff = NULL,
  conf_level = 0.95
)
```

## Arguments

- ...:

  Design results, named by the design, as for
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md).
  They must have been simulated with `keep_trials = TRUE`. The result of
  [`oc_3p3`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md),
  which is free of Monte Carlo error, is allowed as well. Results of
  [`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
  for the same scenarios can be compared with each other and need not
  keep their trials.

- truth:

  The result of
  [`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
  for the same scenarios, as for
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md).
  Not used for results of
  [`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md).

- reference:

  The design with which the others are compared: its number among the
  designs, or its name. Defaults to 1, the first one.

- overdose_cutoff:

  Numeric scalar or `NULL`. A dose whose true DLT probability is above
  this value is an overdose. Defaults to `NULL`, the `tox_limit` of
  `truth`. Not used for results of
  [`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
  which have their own value.

- conf_level:

  Numeric scalar. Level of the confidence intervals, which cover the
  Monte Carlo error only. Defaults to 0.95.

## Value

A data frame of class `c("oc_difference", "data.frame")` with one row
per scenario, design and quantity, and the columns

- scenario, design, reference:

  The scenario and the two designs.

- metric:

  The quantity, one of the columns of the result of
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
  from `pct_correct` to `duration`.

- value, value_reference:

  The quantity for the design and for the reference.

- difference:

  `value - value_reference`.

- se:

  Monte Carlo standard error of the difference.

- lower, upper:

  Limits of its confidence interval.

- paired:

  Whether the trials of the two designs are paired.

- se_independent:

  The standard error that independent trials, as many for each design,
  would have given.

- correlation:

  Correlation of the quantity between the two designs over the trials,
  `NA` without pairing.

- efficiency:

  Relative efficiency `(se_independent / se)^2`, the factor by which
  independent simulations would need more trials for the same precision;
  `NA` without pairing and when `se` is 0.

with the attributes `overdose_cutoff` and `conf_level`.

## Details

With `paired = TRUE` the i-th patient of the dose escalation in the k-th
trial has the same latent variables in every design: a uniform variate
that gives a DLT at every dose whose DLT probability is above it, and
likewise for the response, the grades, the pharmacokinetic outcome and
the time to the next arrival. The outcome of the patient then depends on
the design only through the dose. This is the potential outcome
simulation of Sweeting et al. (2025). Backfilled patients have latent
variables of their own, so that a design with backfilling can be paired
with one without. In the same way the second stage of a design and every
subtrial of a drug combination have their own patients.

In the PKBOIN-12 and TITE-PKBOIN-12 designs the DLT and response
probabilities of a patient depend on the simulated pharmacokinetic value
unless `pk_effect = 0`. With the default `pk_effect = 1` their patients
are therefore not the same as those of the other designs, and less is
gained.

The operating characteristics of one design are not affected: they have
the same distribution, and the same precision, with and without pairing.
What gains is the comparison, and the more so the more often the designs
make the same decisions.

Designs with different seeds, and designs without a seed, are taken as
independent. Designs with the same seed that are not paired are neither
independent nor matched patient by patient, and are refused. The
standard error of a percentage of the patients, which is a ratio of two
averages, comes from the delta method. The intervals use the normal
distribution. They need enough trials in which the designs differ: when
two designs give the same result in every simulated trial, the estimated
standard error is 0, although a rare difference may have been missed.

The 3+3 design can be compared through
[`oc_3p3`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md),
whose values are exact, so that the error of the difference is the one
of the other design.

Results of
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
are compared scenario by scenario, for all scenarios and by the position
of the correct dose. The standard error of the difference comes from the
differences in the single scenarios, so that `paired` is always `TRUE`,
and `se_independent` is the standard error for designs that are
simulated over different scenarios. With `paired = TRUE` in
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
the designs treat the same simulated patients as well. Scenarios without
a correct dose for one of the two designs do not count for
`pct_correct`, so that `value` can then differ from the result of
[`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md).
The correlation is taken over the scenarios, within the levels of the
correct dose when they took turns (`balanced = TRUE`).

## References

Sweeting, M., Slade, D., Jackson, D. and Brock, K. (2025). Potential
outcome simulation for efficient head-to-head comparison of adaptive
dose-finding designs. Biometrics, 81, ujaf012.
[doi:10.1093/biomtc/ujaf012](https://doi.org/10.1093/biomtc/ujaf012)

## See also

[`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md),
[`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md),
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
[`print.oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.oc_difference.md),
[`plot.oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.oc_difference.md)

## Examples

``` r
# How much does a stricter elimination rule change the BOIN design?
scen <- list(
  "Scenario 1" = c(0.05, 0.12, 0.30, 0.45, 0.60),
  "Scenario 2" = c(0.30, 0.45, 0.55, 0.65, 0.75)
)
truth <- oc_scenarios(scen, target = 0.30)
boin <- sim_boin_multi(target = 0.30, scenarios = scen, n_cohort = 10,
                       cohort_size = 3, n_trials = 500, seed = 1,
                       keep_trials = TRUE, paired = TRUE)
strict <- sim_boin_multi(target = 0.30, scenarios = scen, n_cohort = 10,
                         cohort_size = 3, n_trials = 500, seed = 1,
                         extrasafe = TRUE, keep_trials = TRUE,
                         paired = TRUE)
oc_difference(BOIN = boin, "BOIN, extra safe" = strict, truth = truth)
#> Difference from the reference design
#> Overdose: true DLT probability above 0.3 
#> 
#> Scenario 1: BOIN, extra safe - BOIN (paired trials)
#>                                  Design Reference Difference    SE
#> Correct selection (%)             57.60     58.20      -0.60 0.346
#> Patients at the correct dose (%)  40.00     39.86       0.14 0.078
#> Overdose selected (%)             21.60     21.80      -0.20 0.200
#> Patients at overdoses              5.89      5.93      -0.05 0.033
#> No selection (%)                   1.00      0.00       1.00 0.445
#> Patients                          29.04     29.31      -0.27 0.120
#>                                          95% CI Correlation Efficiency
#> Correct selection (%)             [-1.28, 0.08]        0.99       81.7
#> Patients at the correct dose (%)  [-0.01, 0.30]        1.00      207.2
#> Overdose selected (%)             [-0.59, 0.19]        0.99      170.3
#> Patients at overdoses             [-0.11, 0.02]        0.99      150.2
#> No selection (%)                   [0.13, 1.87]           -        1.0
#> Patients                         [-0.51, -0.03]        0.50        1.7
#> 
#> Scenario 2: BOIN, extra safe - BOIN (paired trials)
#>                                  Design Reference Difference    SE
#> Correct selection (%)             55.80     67.20     -11.40 1.423
#> Patients at the correct dose (%)  60.83     63.31      -2.48 0.330
#> Overdose selected (%)             17.00     18.00      -1.00 0.445
#> Patients at overdoses              8.17      8.39      -0.23 0.071
#> No selection (%)                  27.20     14.80      12.40 1.475
#> Patients                          20.85     22.88      -2.03 0.240
#>                                           95% CI Correlation Efficiency
#> Correct selection (%)            [-14.19, -8.61]        0.78        4.6
#> Patients at the correct dose (%)  [-3.12, -1.83]        0.96       27.7
#> Overdose selected (%)             [-1.87, -0.13]        0.97       29.2
#> Patients at overdoses             [-0.37, -0.09]        0.98       53.1
#> No selection (%)                   [9.51, 15.29]        0.68        3.0
#> Patients                          [-2.50, -1.56]        0.84        5.4
```
