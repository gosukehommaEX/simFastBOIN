# Plot the Utility Table of the U-BOIN Design

Draw the table produced by
[`uboin_utility_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_utility_table.md)
as one panel per number of patients with both a DLT and a response.
Within a panel, each cell is a pair of numbers of responses and DLTs,
shaded by the posterior mean utility of the dose and labeled with it.

## Usage

``` r
# S3 method for class 'uboin_utility_table'
plot(x, n_both = NULL, text_size = 1, colors = NULL, digits = 1, ...)
```

## Arguments

- x:

  An object of class `uboin_utility_table`.

- n_both:

  Integer vector or `NULL`. Numbers of patients with both a DLT and a
  response to draw, one panel each. Defaults to every number.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Character vector of three colors, with names `"low"` and `"high"`, the
  ends of the scale, and `"inadmissible"`. Defaults to the palette of
  [`plot.boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin12_decision_table.md).

- digits:

  Integer scalar. Number of decimal places of the utilities. Defaults to
  1.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

The utility depends on the numbers of the four outcomes of a patient.
The numbers of responses, of DLTs and of patients with both determine
them, which is why the cells are spread over several panels. A cell
labeled `"E"` marks counts that make the dose inadmissible, because it
is toxic or futile, and an empty place counts that cannot occur.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`uboin_utility_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_utility_table.md)

## Examples

``` r
tab <- uboin_utility_table(6, tox_upper = 0.30, resp_lower = 0.20)
plot(tab)


plot(tab, n_both = 0:1)
```
