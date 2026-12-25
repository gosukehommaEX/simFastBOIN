# Plot a PoP Decision Table

Draw the decision table produced by
[`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md)
as a grid of colored cells, one per pair of DLT and patient counts, with
the decision letters in each cell.

## Usage

``` r
# S3 method for class 'pop_decision_table'
plot(x, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `pop_decision_table`.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of five colors, with names `"E"`, `"S"`, `"D"`,
  `"EE"` and `"DE"`. Defaults to the palette of
  [`plot.boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_decision_table.md)
  with a darker green for `"EE"`.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

Every cell carries its decision letters, so the figure does not rely on
color alone to convey the decision and remains readable in grayscale.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md)

## Examples

``` r
plot(pop_decision_table(target = 0.25, max_n = 18))
```
