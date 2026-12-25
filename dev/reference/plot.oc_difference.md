# Plot the Differences Between Designs

Draw the result of
[`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md):
one panel per quantity, with the difference from the reference design
and its confidence interval in every scenario. For paired trials a pale
interval shows what independent trials would have given.

## Usage

``` r
# S3 method for class 'oc_difference'
plot(
  x,
  metrics = c("pct_correct", "pct_overdose_selected"),
  text_size = 1,
  ...
)
```

## Arguments

- x:

  An object of class `oc_difference`.

- metrics:

  Character vector. The quantities to draw, see
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md).
  Defaults to `c("pct_correct", "pct_overdose_selected")`.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object.

## Details

Requires the ggplot2 package, which is only suggested by simFastBOIN.
Missing values are left out.

## See also

[`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md),
[`print.oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.oc_difference.md)

## Examples

``` r
scen <- list("Scenario 1" = c(0.10, 0.25, 0.40, 0.55),
             "Scenario 2" = c(0.05, 0.10, 0.20, 0.30))
truth <- oc_scenarios(scen, target = 0.30)
boin <- sim_boin_multi(target = 0.30, scenarios = scen, n_cohort = 10,
                       cohort_size = 3, n_trials = 300, seed = 1,
                       keep_trials = TRUE, paired = TRUE)
pop <- sim_pop_multi(target = 0.30, scenarios = scen, n_cohort = 10,
                     cohort_size = 3, n_trials = 300, seed = 1,
                     keep_trials = TRUE, paired = TRUE)
plot(oc_difference(BOIN = boin, PoP = pop, truth = truth))
```
