# Plot the Results over Many Scenarios

Draw the averages of
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
by the position of the correct dose with their 95% confidence intervals,
and the average over all scenarios as a dashed line. Several designs are
drawn together by
[`plot.oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.oc_compare.md).

## Usage

``` r
# S3 method for class 'random_oc'
plot(
  x,
  metrics = c("pct_correct", "pct_patients_correct", "pct_overdose_selected",
    "pct_patients_overdose"),
  text_size = 1,
  ...
)
```

## Arguments

- x:

  An object of class `random_oc`.

- metrics:

  Character vector. The quantities to draw, one panel each, by the names
  of the columns of `x$oc`.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object.

## Details

Requires the ggplot2 package, which is only suggested by simFastBOIN.

## See also

[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md),
[`print.random_oc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.random_oc.md)

## Examples

``` r
scenarios <- random_tox_scenarios(n_scenarios = 1000, n_doses = 5,
                                  target = 0.30)
x <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
                          n_cohort = 10, cohort_size = 3)
plot(x)
```
