# Plot the Decision Boundaries of the gBOIN Design

Draw the boundaries of
[`gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md)
as one bar per number of patients, split into the total toxicity scores
that lead to escalation, to staying, to de-escalation and to
elimination.

## Usage

``` r
# S3 method for class 'gboin_boundary'
plot(x, cohort_size = NULL, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `gboin_boundary`.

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

The regions meet at the limits of the total score, the component
`limits` of `x`, and the labels give the totals that the scores can
give, `b_esc`, `b_deesc` and `b_elim`. The bars end shortly above the
largest elimination boundary, because every higher total also eliminates
the dose; a line below the figure says so. The safety stopping boundary
of `extrasafe = TRUE` is not drawn.

A region too low for its label is drawn without it; the print method
gives every limit.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md),
[`print.gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.gboin_boundary.md)

## Examples

``` r
bd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
                     max_n = 18)
plot(bd, cohort_size = 3)
```
