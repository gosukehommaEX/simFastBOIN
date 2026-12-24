# Plot the Decisions of the iBOIN Design

Draw the decisions that follow from the boundaries of
[`iboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md)
as one panel per dose. Within a panel, each cell is a pair of patient
and DLT counts, colored by its decision and labeled with the decision
letter, as in
[`plot.boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_decision_table.md).

## Usage

``` r
# S3 method for class 'iboin_boundary'
plot(x, dose = NULL, cohort_size = NULL, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `iboin_boundary`.

- dose:

  Integer vector or `NULL`. Doses to draw, one panel each. Defaults to
  every dose.

- cohort_size:

  Integer scalar or `NULL`. When supplied, only the numbers of patients
  that are multiples of `cohort_size` are drawn.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of four colors, with names `"E"`, `"S"`, `"D"`
  and `"DE"`. Defaults to the palette of
  [`plot.boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_decision_table.md).

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

The panel of a dose gives its prior DLT probability. The numbers of DLTs
above the largest elimination boundary are left out, because they
eliminate the dose at every number of patients drawn; a line below the
figure says so. The safety stopping boundary of `extrasafe = TRUE` is
not drawn.

Every cell carries its decision letter, so the figure does not rely on
color alone. With many numbers of patients the cells become narrow; use
`cohort_size` or `dose`, or enlarge the figure. Requires the ggplot2
package, which is only suggested by simFastBOIN rather than required.

## See also

[`iboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md),
[`print.iboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.iboin_boundary.md)

## Examples

``` r
# Table 1 of Zhou et al. (2021)
bd <- iboin_boundary(
  target = 0.30, skeleton = c(0.10, 0.19, 0.30, 0.42, 0.54),
  prior_ess = 3, max_n = 30
)
plot(bd, cohort_size = 3)


plot(bd, dose = c(1, 5), cohort_size = 3)
```
