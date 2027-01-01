# Simulation over random scenarios

## Why random scenarios

The operating characteristics of a design are usually given for a
handful of scenarios that somebody has chosen. A design can look better
or worse than another one because of this choice. Many articles
therefore add a simulation over thousands of scenarios generated at
random, in which every dose is the correct one equally often, and report
averages.

The package does this in three steps.

- [`random_tox_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
  generates DLT probabilities, and
  [`random_tox_resp_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
  DLT and response probabilities.
- [`sim_random_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
  simulates a design over all of them in one call.
- [`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
  and
  [`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
  set the results of several designs side by side, as for a few
  scenarios in
  [`vignette("simFastBOIN-comparison")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-comparison.md).

The true probabilities are only used to draw the outcomes of the
patients. The decisions of a design never depend on them, so that the
C++ engines can change them from trial to trial. Ten thousand scenarios
with one trial each take little longer than one scenario with ten
thousand trials.

## Random dose-toxicity scenarios

``` r

scenarios <- random_tox_scenarios(n_scenarios = 10000, n_doses = 5,
                                  target = 0.30)
scenarios
#> 10,000 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> 
#> Average DLT probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> MTD at dose 1     2,000 0.31 0.48 0.57 0.67 0.76
#> MTD at dose 2     2,000 0.12 0.30 0.48 0.60 0.71
#> MTD at dose 3     2,000 0.08 0.16 0.30 0.49 0.63
#> MTD at dose 4     2,000 0.06 0.13 0.19 0.30 0.49
#> MTD at dose 5     2,000 0.05 0.10 0.15 0.20 0.29
```

The default is the pseudo-uniform algorithm of Clertant and O’Quigley
(2017), in the form in which Zhou et al. (2021) and Fu, Zhou and Lee
(2025) describe it: sorted uniform DLT probabilities below a random
upper bound, for a given level of the MTD. The levels of the MTD take
turns (`balanced = TRUE`).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the first
scenarios of every level and, as a thick line, the average of all.

``` r

plot(scenarios)
```

![](simFastBOIN-random-scenarios_files/figure-html/scenarios-plot-1.png)

In some of these scenarios the DLT probability of the MTD is far from
the target, or two doses are almost the same. Zhou et al. (2021)
required that the MTD be within 0.05 of the target and the doses next to
it between 0.05 and 0.30 away. Two arguments do this.

``` r

random_tox_scenarios(n_scenarios = 10000, n_doses = 5, target = 0.30,
                     max_distance = 0.05, step_range = c(0.05, 0.30))
#> 10,000 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> 
#> Average DLT probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> MTD at dose 1     2,000 0.30 0.43 0.54 0.64 0.74
#> MTD at dose 2     2,000 0.13 0.30 0.44 0.56 0.69
#> MTD at dose 3     2,000 0.08 0.17 0.30 0.45 0.59
#> MTD at dose 4     2,000 0.06 0.12 0.19 0.30 0.45
#> MTD at dose 5     2,000 0.05 0.10 0.15 0.20 0.30
```

`method = "probit"` gives the algorithm of Paoletti et al. (2004) as Liu
and Yuan (2015) used it. Its argument `mean_step` sets the average
difference between the MTD and the doses next to it, and with it the
difficulty of the scenarios.

## One design over all scenarios

[`sim_random_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
takes the simulation function of the design, the scenarios and the other
arguments of that function.

``` r

boin <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
                             n_cohort = 10, cohort_size = 3,
                             paired = TRUE, keep_trials = TRUE)
boin
#> BOIN over 10,000 scenarios, 1 trial each
#> Correct: the true MTD; overdose: true DLT probability above 0.3
#> 
#>                  Scenarios Correct (%) Pts at correct (%) Overdose sel. (%)
#> All scenarios       10,000        52.3               37.7              36.1
#>   standard error                  0.50               0.22              0.47
#> MTD at dose 1        2,000        59.7               65.7              43.3
#> MTD at dose 2        2,000        53.3               44.0              40.6
#> MTD at dose 3        2,000        48.6               34.7              40.8
#> MTD at dose 4        2,000        46.0               26.4              36.6
#> MTD at dose 5        2,000        54.0               26.5              19.4
#>                  Pts at overdose (%) No selection (%) Patients
#> All scenarios                   33.3              5.0     27.1
#>   standard error                0.27             0.20     0.05
#> MTD at dose 1                   65.6             22.6     20.8
#> MTD at dose 2                   42.7              1.4     27.2
#> MTD at dose 3                   34.0              0.7     28.7
#> MTD at dose 4                   24.5              0.4     29.3
#> MTD at dose 5                   10.0              0.1     29.6
```

The first row is the average over all scenarios, with its standard error
below. The other rows are averages over the scenarios with the MTD at
one level. The quantities are those of
[`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md).

An overdose is a dose with a true DLT probability above the target,
unless `overdose_cutoff` says otherwise. The MTD is the dose closest to
the target, so in many of these scenarios it lies above the target
itself. Selecting it is then both correct and an overdose, and the two
percentages can add up to more than 100.

``` r

plot(boin)
```

![](simFastBOIN-random-scenarios_files/figure-html/boin-plot-1.png)

## Several designs

The PoP design of Fu, Zhou and Lee (2025) runs over the same scenarios.
The 3+3 design needs no simulation, because
[`oc_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md)
gives its exact operating characteristics in every scenario.

``` r

pop <- sim_random_scenarios(sim_pop, scenarios, target = 0.30,
                            n_cohort = 10, cohort_size = 3,
                            paired = TRUE, keep_trials = TRUE)
three <- sim_random_scenarios(oc_3p3, scenarios)
comparison <- oc_compare(BOIN = boin, PoP = pop, "3+3" = three)
print(comparison[comparison$scenario == "All scenarios", ])
#> Comparison of 3 design(s) with the true doses over 10,000 scenarios
#> Correct: the true MTD for designs selecting an MTD, the true OBD for designs selecting an OBD
#> Overdose: true DLT probability above 0.3 
#> 
#> All scenarios
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        52.3               37.7              36.1             9.0
#> PoP (MTD)         54.1               39.6              38.1            10.0
#> 3+3 (MTD)         30.1               27.0              17.3             3.1
#>            No selection (%) Patients
#> BOIN (MTD)              5.0     27.1
#> PoP (MTD)               3.7     29.2
#> 3+3 (MTD)              16.6     11.5
```

``` r

plot(comparison)
```

![](simFastBOIN-random-scenarios_files/figure-html/compare-plot-1.png)

[`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
compares the designs scenario by scenario, which removes the variation
between the scenarios from the difference. With `paired = TRUE` and
`keep_trials = TRUE`, as above, the designs also treat the same
simulated patients.

``` r

difference <- oc_difference(BOIN = boin, PoP = pop)
difference
#> Difference from the reference design over 10,000 scenarios
#> Overdose: true DLT probability above 0.3 
#> 
#> All scenarios: PoP - BOIN (paired by scenario)
#>                                  Design Reference Difference    SE
#> Correct selection (%)             54.08     52.32       1.76 0.323
#> Patients at the correct dose (%)  39.64     37.72       1.92 0.118
#> Overdose selected (%)             38.12     36.14       1.98 0.264
#> Patients at overdoses             10.03      9.03       0.99 0.037
#> No selection (%)                   3.69      5.02      -1.33 0.146
#> Patients                          29.24     27.12       2.12 0.039
#>                                          95% CI Correlation Efficiency
#> Correct selection (%)              [1.13, 2.39]        0.79        4.7
#> Patients at the correct dose (%)   [1.69, 2.15]        0.87        7.4
#> Overdose selected (%)              [1.46, 2.50]        0.85        6.5
#> Patients at overdoses              [0.92, 1.07]        0.90        9.6
#> No selection (%)                 [-1.62, -1.04]        0.71        3.3
#> Patients                           [2.05, 2.20]        0.55        2.2
```

Over all scenarios, PoP selects the MTD more often by 1.8 points, with a
standard error of 0.32 points. Independent simulations would need 4.7
times as many trials for the same precision.

## How many trials per scenario?

An average over random scenarios varies with the scenarios and with the
trials. For the same total number of trials, one trial in each scenario
(`n_trials = 1`, the default) gives the smallest standard error, since
every trial then brings a new scenario.

More trials per scenario show how much a quantity varies between the
scenarios. The results of every scenario are in `by_scenario`.

``` r

several <- random_tox_scenarios(n_scenarios = 200, n_doses = 5, target = 0.30)
x <- sim_random_scenarios(sim_boin, several, n_trials = 1000, target = 0.30,
                          n_cohort = 10, cohort_size = 3)
round(do.call(rbind, tapply(x$by_scenario$pct_correct, x$by_scenario$group,
                            quantile)))
#>               0% 25% 50% 75% 100%
#> MTD at dose 1 27  50  59  71   88
#> MTD at dose 2 24  43  53  69   99
#> MTD at dose 3 23  37  43  60   96
#> MTD at dose 4 19  31  40  47   84
#> MTD at dose 5 24  42  57  64   91
```

The rows are the levels of the MTD, and the columns the quartiles of the
percentage of correct selection over the scenarios. The spread is large:
the percentage depends on how far the doses next to the MTD are from the
target.

## DLT and response

[`random_tox_resp_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
follows the algorithm of Takeda, Zhu and Hirakawa (2025), for designs
that select an optimal biological dose (OBD). The OBD is the dose with
the highest utility, and all levels are the OBD equally often. Above the
OBD the response probability stays constant in about two thirds of the
scenarios. In the others it increases up to a dose drawn at random and
decreases after it.

``` r

et_scenarios <- random_tox_resp_scenarios(n_scenarios = 5000, n_doses = 5,
                                          target = 0.30, target_resp = 0.25)
et_scenarios
#> 5,000 random scenarios with 5 doses
#> Target DLT probability: 0.3 
#> OBD: DLT probability below 0.359 and response probability above 0.247 
#> 
#> Average DLT probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> OBD at dose 1     1,000 0.10 0.22 0.33 0.45 0.58
#> OBD at dose 2     1,000 0.07 0.14 0.26 0.37 0.50
#> OBD at dose 3     1,000 0.07 0.13 0.19 0.32 0.47
#> OBD at dose 4     1,000 0.06 0.12 0.17 0.23 0.38
#> OBD at dose 5     1,000 0.05 0.11 0.16 0.21 0.27
#> 
#> Average response probabilities
#>               Scenarios  DL1  DL2  DL3  DL4  DL5
#> OBD at dose 1     1,000 0.50 0.48 0.45 0.42 0.38
#> OBD at dose 2     1,000 0.23 0.52 0.49 0.46 0.42
#> OBD at dose 3     1,000 0.17 0.34 0.55 0.51 0.44
#> OBD at dose 4     1,000 0.12 0.25 0.38 0.55 0.48
#> OBD at dose 5     1,000 0.11 0.21 0.32 0.44 0.59
```

``` r

plot(et_scenarios)
```

![](simFastBOIN-random-scenarios_files/figure-html/et-plot-1.png)

``` r

settings <- list(scenarios = et_scenarios, target = 0.30, target_resp = 0.25,
                 n_cohort = 12, cohort_size = 3, paired = TRUE)
et <- do.call(sim_random_scenarios, c(sim_boin_et, settings))
et_utility <- do.call(sim_random_scenarios,
                      c(sim_boin_et, settings,
                        list(obd_method = "utility_scoring")))
boin12 <- do.call(sim_random_scenarios, c(sim_boin12, settings))
et_comparison <- oc_compare("BOIN-ET" = et, "BOIN-ET, utility" = et_utility,
                            BOIN12 = boin12)
print(et_comparison[et_comparison$scenario == "All scenarios", ])
#> Comparison of 3 design(s) with the true doses over 5,000 scenarios
#> Correct: the true MTD for designs selecting an MTD, the true OBD for designs selecting an OBD
#> Overdose: true DLT probability above 0.359 
#> 
#> All scenarios
#>                        Correct (%) Pts at correct (%) Overdose sel. (%)
#> BOIN-ET (OBD)                 39.8               35.0               1.1
#> BOIN-ET, utility (OBD)        40.3               35.0               1.3
#> BOIN12 (OBD)                  48.1               36.3               1.8
#>                        Pts at overdose No selection (%) Patients
#> BOIN-ET (OBD)                      0.5              0.6     35.9
#> BOIN-ET, utility (OBD)             0.5              0.6     35.9
#> BOIN12 (OBD)                       1.9              1.8     35.7
```

The scenarios define the OBD by the utility. BOIN-ET selects by default
the admissible dose with the highest response rate, a different aim, and
is judged by the same OBD here.

## Scenarios of your own

Every design of the package can be simulated over many scenarios, also
those with toxicity grades, pharmacokinetic outcomes or two drugs. The
articles give no complete algorithm for random scenarios of these kinds,
so that the scenarios are given as a list, with one element per scenario
that holds the true values of the simulation function.
[`oc_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
finds the correct doses. Here the DLT probabilities of 1,000
combinations of two drugs come from a logistic model without interaction
with random steps between the dose levels.

``` r

set.seed(1)
combinations <- lapply(1:1000, function(i) {
  a <- cumsum(c(0, runif(2, 0.3, 1.2)))
  b <- cumsum(c(0, runif(2, 0.3, 1.2)))
  list(p_true = plogis(runif(1, -3.5, -0.5) + outer(a, b, "+")))
})
comb_truth <- oc_scenarios(combinations, target = 0.30)
sim_random_scenarios(sim_comb_boin, combinations, truth = comb_truth,
                     target = 0.30, n_cohort = 16, cohort_size = 3)
#> BOIN combination over 1,000 scenarios, 1 trial each
#> Correct: the true MTD; overdose: true DLT probability above 0.3
#> 
#>                  Scenarios Correct (%) Pts at correct (%) Overdose sel. (%)
#> All scenarios        1,000        41.0               27.3              46.9
#>   standard error                  1.56               0.82              1.58
#>                  Pts at overdose (%) No selection (%) Patients
#> All scenarios                   45.1              4.9     35.5
#>   standard error                0.98             0.68     0.36
```

For combinations, the scenarios are grouped by the number of correct
combinations, which is one in all of these scenarios, so that only the
average over all scenarios is shown.

[`as.list()`](https://rdrr.io/r/base/list.html) goes the other way: it
turns some of the generated scenarios into the list that
[`oc_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
and the functions ending in `_multi` take.

``` r

as.list(scenarios, which = 3:4)
#> $`Scenario 3`
#> $`Scenario 3`$p_true
#> [1] 0.007217663 0.050881047 0.549079872 0.676095425 0.726979624
#> 
#> 
#> $`Scenario 4`
#> $`Scenario 4`$p_true
#> [1] 0.04181747 0.09540832 0.19050674 0.29915988 0.34671121
```

## Results of articles

Three scripts in `inst/reproduce/` compare the package with averages
over random scenarios in articles, within four standard errors plus the
rounding.

- **Liu and Yuan (2015), Table 3.** 16 of the 18 values of the BOIN
  design agree. The article does not give the means of its normal
  variates, which are chosen here to match its average step sizes; the
  values that differ belong to the largest step size.
- **Fu, Zhou and Lee (2025), Tables 2 and A2.** 282 of the 282 values of
  the PoP and BOIN designs agree.
- **Takeda, Zhu and Hirakawa (2025), Tables 3 and S8.** Only 9 of the
  108 values agree, although the scenarios follow the algorithm of the
  article step by step and the values of its fixed scenarios are
  reproduced. The averages of this package should not be set beside
  those of the article.

The generated probabilities were also compared with separate programs in
Python, which follow the descriptions in the articles, and the trials of
every design with those of one call per scenario; see the article [How
the package is
checked](https://gosukehommaex.github.io/simFastBOIN/articles/simFastBOIN-validation.html).

## References

Clertant, M. and O’Quigley, J. (2017). Semiparametric dose finding
methods. *Journal of the Royal Statistical Society: Series B*, 79,
1487-1508.

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. *Journal of the American Statistical
Association*, 120(552), 2646-2657.

Liu, S. and Yuan, Y. (2015). Bayesian optimal interval designs for phase
I clinical trials. *Journal of the Royal Statistical Society: Series C*,
64, 507-523.

Paoletti, X., O’Quigley, J. and Maccario, J. (2004). Design efficiency
in dose finding studies. *Computational Statistics and Data Analysis*,
45, 197-214.

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. *Pharmaceutical Statistics*, 24(2), e2470.

Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
Incorporating historical information to improve phase I clinical trials.
*Pharmaceutical Statistics*, 20, 1017-1034.
