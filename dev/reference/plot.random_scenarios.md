# Plot Random Scenarios

Draw some of the scenarios of
[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
or
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
as thin lines, with one panel per level of the MTD or the OBD, and the
average of all scenarios of the panel as a thick line.

## Usage

``` r
# S3 method for class 'random_scenarios'
plot(x, n_curves = 30, text_size = 1, ...)
```

## Arguments

- x:

  An object of class `random_scenarios`.

- n_curves:

  Integer scalar. Largest number of scenarios per panel that are drawn,
  the first ones. Defaults to 30.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object. The dotted line marks the target DLT probability.

## Details

Requires the ggplot2 package, which is only suggested by simFastBOIN.

## See also

[`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
[`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md),
[`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)

## Examples

``` r
plot(random_tox_scenarios(n_scenarios = 1000, n_doses = 5, target = 0.30))
```
