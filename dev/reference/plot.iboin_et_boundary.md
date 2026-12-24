# Plot the Decisions of the iBOIN-ET Design

Draw the decisions that follow from the boundaries of
[`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md),
for given numbers of patients (rows of panels) at every dose (columns of
panels). Within a panel, each cell is a pair of numbers of responses and
DLTs, colored by its decision and labeled with the decision code.

## Usage

``` r
# S3 method for class 'iboin_et_boundary'
plot(x, n = NULL, dose = NULL, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `iboin_et_boundary`.

- n:

  Integer vector or `NULL`. Numbers of patients to draw. Defaults to 3
  and 6, or to the largest number of the boundaries when it is below 3.

- dose:

  Integer vector or `NULL`. Doses to draw. Defaults to every dose.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of four colors, with names `"E"`, `"S"`, `"D"`
  and `"E/S/D"`. Defaults to the palette of
  [`plot.boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_et_decision_table.md).

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

The boundaries depend on the dose through the prior information, so that
the same counts can lead to other decisions at another dose. The figure
shows the decision rule alone: the rules that exclude a dose for its
toxicity or its response are arguments of
[`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md)
and not part of the boundaries.

Every cell carries its decision code, so the figure does not rely on
color alone. Requires the ggplot2 package, which is only suggested by
simFastBOIN rather than required.

## See also

[`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md),
[`print.iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.iboin_et_boundary.md)

## Examples

``` r
# Scenario 1 of Zhao, Liu and Takeda (2023)
bd <- iboin_et_boundary(
  target = 0.30, target_resp = 0.50,
  skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
  skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
  prior_ess = 5, max_n = 12
)
plot(bd)


plot(bd, n = 9, dose = c(1, 3, 5))
```
