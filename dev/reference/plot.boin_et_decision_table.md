# Plot a BOIN-ET Decision Table

Draw the decision table produced by
[`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md)
as one panel per number of patients. Within a panel, each cell is a pair
of numbers of responses and DLTs, colored by its decision and labeled
with the decision code.

## Usage

``` r
# S3 method for class 'boin_et_decision_table'
plot(x, n = NULL, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `boin_et_decision_table`.

- n:

  Integer vector or `NULL`. Numbers of patients to draw, one panel each.
  Defaults to every number in the table.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of four colors, with names `"E"`, `"S"`, `"D"`
  and `"E/S/D"`. Defaults to the palette of
  [`plot.boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_decision_table.md)
  with a pale violet for `"E/S/D"`.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

An asterisk marks the counts for which the dose is no longer admissible,
as in
[`print.boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin_et_decision_table.md).
Every cell carries its decision code, so the figure does not rely on
color alone. The labels become smaller with the number of patients; draw
fewer panels through `n` or enlarge the figure when they are hard to
read. Requires the ggplot2 package, which is only suggested by
simFastBOIN rather than required.

## See also

[`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md),
[`print.boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin_et_decision_table.md),
[`plot.boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_et_boundary.md)

## Examples

``` r
# Table 2 of Takeda et al. (2018)
tab <- boin_et_decision_table(target = 0.30, target_resp = 0.60, n = c(3, 6))
plot(tab)


plot(tab, n = 6)
```
