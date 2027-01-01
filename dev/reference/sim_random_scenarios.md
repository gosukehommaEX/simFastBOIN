# Simulate a Design over Many Scenarios at Once

Simulate one of the designs of the package over many scenarios, usually
generated at random by
[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
or
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md),
and average the operating characteristics over them. All scenarios are
simulated in one call of the C++ engine, so that ten thousand scenarios
with one trial each take little longer than one scenario with ten
thousand trials.

## Usage

``` r
sim_random_scenarios(
  design,
  scenarios,
  n_trials = 1,
  ...,
  truth = NULL,
  overdose_cutoff = NULL,
  keep_trials = FALSE,
  seed = 123,
  paired = FALSE
)
```

## Arguments

- design:

  The simulation function of the design, for example `sim_boin` or
  `sim_bf_boin_et`, or its name. Every function that simulates one
  scenario can be used, and `oc_3p3` for the 3+3 design.

- scenarios:

  The scenarios: the result of
  [`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
  or
  [`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md),
  or a list with one element per scenario. Such an element is a list
  with the true values that the simulation function takes, for example
  `p_true` and `p_resp`, `p_grade` and `p_resp_grade`, or `pk_true`; all
  scenarios have the same number of doses.

- n_trials:

  Integer scalar. Number of trials per scenario. Defaults to 1, which
  gives the most precise averages for a given total number of trials;
  see the details.

- ...:

  The other arguments of the simulation function, with their full names,
  for example `target`, `n_cohort` and `cohort_size`.

- truth:

  The result of
  [`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md)
  for the same scenarios with the same names. It is needed when
  `scenarios` is a list, to know the correct doses, except for
  [`sim_waterfall`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md),
  whose true doses follow from `target`.

- overdose_cutoff:

  Numeric scalar or `NULL`. A dose whose true DLT probability is above
  this value is an overdose. Defaults to `NULL`, the `tox_limit` of the
  scenarios or of `truth`, and the target for scenarios of
  [`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md).

- keep_trials:

  Logical scalar. Whether to keep the dose selected and the numbers of
  patients, DLTs and responses per dose of every trial. Defaults to
  `FALSE`.

- seed:

  Integer scalar or `NULL`. Random seed; the state of the random number
  generator is restored on exit. Defaults to 123. Use `NULL` to continue
  the current random number stream.

- paired:

  Logical scalar. Whether the simulated patients are the same as in
  other designs with the same seed and number of trials, as described in
  [`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md).
  Defaults to `FALSE`.

## Value

An object of class `random_oc`, a list with

- oc:

  Data frame of the averages: one row for all scenarios, and one for
  each position of the correct dose. The columns are `scenario` (the
  group), `n_scenarios` and the quantities of
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
  from `pct_correct` to `duration`.

- se:

  Data frame of the same form with the standard errors.

- by_scenario:

  Data frame with one row per scenario: its name, its group and the same
  quantities.

- design, target_type:

  The name of the design, and whether it selects an MTD or an OBD.

- p_true:

  Matrix of the DLT probabilities, one row per scenario.

- true_values, correct, strata:

  List of the true values given to the design, a logical matrix that
  marks the correct doses, and the level of the correct dose when the
  levels took turns (`balanced = TRUE`), otherwise `NULL`; one row or
  element per scenario.

- overdose_cutoff, n_scenarios, n_trials, settings:

  The settings; `settings` holds the arguments of the design.

- trials:

  With `keep_trials = TRUE`, a list with the vector `scenario`,
  `selected`, the dose selected in every trial (its number, combinations
  counted column by column, or `NA`), `n_pts`, `n_tox` and `n_resp`,
  matrices with the patients, DLTs and responses per dose, and
  `duration`; what the design does not record is `NULL`.

It has [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
Several results go to
[`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
and
[`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md).

## Details

The true values are used to draw the outcomes of the patients only. The
decisions of a design never depend on them, so that they can change from
trial to trial inside the engine. With `paired = TRUE`, the trials of
scenario \\s\\ are the trials \\(s - 1) m + 1\\, ..., \\s m\\ of the
simulation function with the true values of that scenario, where \\m\\
is `n_trials`. More than 200,000 trials are simulated in blocks of that
size, and the blocks after the first one have seeds derived from `seed`.

A quantity averaged over random scenarios varies with the scenarios and
with the trials. For the same total number of trials, one trial in each
scenario therefore gives the smallest standard error. More trials per
scenario are needed to see how a quantity varies between scenarios, for
example the percentage of correct selection in `by_scenario`. The
standard errors cover both sources of variation. For scenarios whose
correct doses were spread evenly over the dose levels
(`balanced = TRUE`), those of the averages over all scenarios are the
standard errors of a sample stratified by the level, since the number of
scenarios per level does not vary. Otherwise the scenarios count as a
random sample.

Scenarios without a correct dose do not count for `pct_correct`. The
percentages of the patients are ratios of the averages over all
scenarios, not averages of the ratios.

The correct doses of generated scenarios belong to the scenarios and not
to the design. In scenarios of
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
the OBD has the highest utility for the scores `psi00` and `psi11` of
that function, and is not found again when a design has other scores or
another `target_resp`.

The correct MTD is the dose closest to the target, so in many random
scenarios its DLT probability is above the target. With the default
`overdose_cutoff`, selecting it is then both a correct selection and an
overdose, and the two percentages can add up to more than 100.

For the waterfall design, a selection is correct when all the MTDs agree
with the true contour, patients at the correct dose are those treated on
the contour as in
[`sim_waterfall`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md),
and an overdose is selected when one of the MTDs is an overdose.

The 3+3 design needs no simulation: with `design = oc_3p3`, the
quantities of every scenario are exact, and the standard errors come
from the choice of the scenarios alone.

## References

Liu, S. and Yuan, Y. (2015). Bayesian optimal interval designs for phase
I clinical trials. Journal of the Royal Statistical Society: Series C,
64, 507-523.
[doi:10.1111/rssc.12089](https://doi.org/10.1111/rssc.12089)

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. Pharmaceutical Statistics, 24, e2470.
[doi:10.1002/pst.2470](https://doi.org/10.1002/pst.2470)

## See also

[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md),
[`plot.random_oc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.random_oc.md),
[`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md),
[`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)

## Examples

``` r
# BOIN and 3+3 over 5,000 random scenarios
scenarios <- random_tox_scenarios(n_scenarios = 5000, n_doses = 5,
                                  target = 0.30)
boin <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
                             n_cohort = 10, cohort_size = 3)
boin
#> BOIN over 5,000 scenarios, 1 trial each
#> Correct: the true MTD; overdose: true DLT probability above 0.3
#> 
#>                  Scenarios Correct (%) Pts at correct (%) Overdose sel. (%)
#> All scenarios        5,000        51.4               37.7              35.0
#>   standard error                  0.70               0.30              0.66
#> MTD at dose 1        1,000        61.0               64.8              44.5
#> MTD at dose 2        1,000        51.4               43.3              41.8
#> MTD at dose 3        1,000        48.2               35.0              37.5
#> MTD at dose 4        1,000        43.5               25.8              32.6
#> MTD at dose 5        1,000        52.9               27.0              18.7
#>                  Pts at overdose (%) No selection (%) Patients
#> All scenarios                   33.3              4.7     27.3
#>   standard error                0.39             0.28     0.06
#> MTD at dose 1                   66.5             20.8     21.4
#> MTD at dose 2                   43.8              1.3     27.4
#> MTD at dose 3                   33.2              1.0     28.7
#> MTD at dose 4                   22.9              0.2     29.3
#> MTD at dose 5                   10.3              0.2     29.6
three <- sim_random_scenarios(oc_3p3, scenarios)
oc_compare(BOIN = boin, "3+3" = three)
#> Comparison of 2 design(s) with the true doses over 5,000 scenarios
#> Correct: the true MTD for designs selecting an MTD, the true OBD for designs selecting an OBD
#> Overdose: true DLT probability above 0.3 
#> 
#> All scenarios
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        51.4               37.7              35.0             9.1
#> 3+3 (MTD)         30.2               27.0              17.3             3.1
#>            No selection (%) Patients
#> BOIN (MTD)              4.7     27.3
#> 3+3 (MTD)              16.6     11.5
#> 
#> MTD at dose 1
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        61.0               64.8              44.5            14.2
#> 3+3 (MTD)         39.0               61.8              24.3             4.8
#>            No selection (%) Patients
#> BOIN (MTD)             20.8     21.4
#> 3+3 (MTD)              49.9      6.8
#> 
#> MTD at dose 2
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        51.4               43.3              41.8            12.0
#> 3+3 (MTD)         33.3               37.9              21.3             4.0
#>            No selection (%) Patients
#> BOIN (MTD)              1.3     27.4
#> 3+3 (MTD)              15.0      9.5
#> 
#> MTD at dose 3
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        48.2               35.0              37.5             9.5
#> 3+3 (MTD)         29.4               25.7              17.7             3.3
#>            No selection (%) Patients
#> BOIN (MTD)              1.0     28.7
#> 3+3 (MTD)               8.3     12.0
#> 
#> MTD at dose 4
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        43.5               25.8              32.6             6.7
#> 3+3 (MTD)         22.7               18.0              15.3             2.4
#>            No selection (%) Patients
#> BOIN (MTD)              0.2     29.3
#> 3+3 (MTD)               6.0     14.0
#> 
#> MTD at dose 5
#>            Correct (%) Pts at correct (%) Overdose sel. (%) Pts at overdose
#> BOIN (MTD)        52.9               27.0              18.7             3.0
#> 3+3 (MTD)         26.4               13.9               8.1             0.9
#>            No selection (%) Patients
#> BOIN (MTD)              0.2     29.6
#> 3+3 (MTD)               3.8     15.3

# A design with a DLT and a response per patient
scenarios <- random_tox_resp_scenarios(n_scenarios = 1000, n_doses = 5,
                                       target = 0.30, target_resp = 0.25)
sim_random_scenarios(sim_boin12, scenarios, target = 0.30,
                     target_resp = 0.25, n_cohort = 12, cohort_size = 3)
#> BOIN12 over 1,000 scenarios, 1 trial each
#> Correct: the true OBD; overdose: true DLT probability above 0.359
#> 
#>                  Scenarios Correct (%) Pts at correct (%) Overdose sel. (%)
#> All scenarios        1,000        49.1               36.5               2.7
#>   standard error                  1.54               0.81              0.51
#> OBD at dose 1          200        67.0               54.6               3.5
#> OBD at dose 2          200        52.5               43.3               6.0
#> OBD at dose 3          200        51.5               36.0               3.0
#> OBD at dose 4          200        41.0               26.9               1.0
#> OBD at dose 5          200        33.5               21.7               0.0
#>                  Pts at overdose (%) No selection (%) Patients
#> All scenarios                    5.3              2.6     35.6
#>   standard error                0.38             0.50     0.08
#> OBD at dose 1                   10.1              2.0     35.5
#> OBD at dose 2                    8.1              3.5     35.7
#> OBD at dose 3                    5.2              1.5     35.9
#> OBD at dose 4                    2.9              4.5     35.3
#> OBD at dose 5                    0.0              1.5     35.9

# Scenarios given as a list
scen <- list(list(p_true = c(0.05, 0.15, 0.30, 0.45)),
             list(p_true = c(0.30, 0.40, 0.50, 0.60)))
sim_random_scenarios(sim_boin, scen, n_trials = 500, target = 0.30,
                     n_cohort = 10, cohort_size = 3,
                     truth = oc_scenarios(scen, target = 0.30))
#> BOIN over 2 scenarios, 500 trials each
#> Correct: the true MTD; overdose: true DLT probability above 0.3
#> 
#>                  Scenarios Correct (%) Pts at correct (%) Overdose sel. (%)
#> All scenarios            2        57.3               48.1              21.3
#>   standard error                  1.90              12.11              2.70
#> MTD at dose 1            1        59.2               62.3              24.0
#> MTD at dose 3            1        55.4               37.5              18.6
#>                  Pts at overdose (%) No selection (%) Patients
#> All scenarios                   26.3              8.4     25.5
#>   standard error                9.84             8.40     3.64
#> MTD at dose 1                   37.7             16.8     21.8
#> MTD at dose 3                   17.6              0.0     29.1
```
