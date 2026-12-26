# Plot the Decision Table of the TITE-BOIN-ET and TITE-gBOIN-ET Designs

Draw the limits of
[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
as one bar per number of events, or total score, split into the
effective sample sizes that make the toxicity low or high and the
efficacy high.

## Usage

``` r
# S3 method for class 'tite_boin_et_decision_table'
plot(x, text_size = 1, colors = NULL, digits = 2, ...)
```

## Arguments

- x:

  An object of class `tite_boin_et_decision_table`.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of the colors, with the names of
  [`plot.gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.gboin_et_decision_table.md).
  `"excluded"` is the color of the marks of the exclusion rules.

- digits:

  Integer scalar. Number of decimals of the limits. Lower limits are
  rounded up and upper limits down, so that a value within a rounded
  limit is within the limit. Defaults to 2.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

A bar begins at the total itself, or the total normalized score, because
the patients with an event count fully in the effective sample size, and
ends at `max_n`. The exclusion rules refer to the number of patients
treated and not to the effective sample size; they are not drawn, and
[`print.tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.tite_boin_et_decision_table.md)
shows them.

A region too low for its label is drawn without it; the print method
gives every limit.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md),
[`print.tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.tite_boin_et_decision_table.md)

## Examples

``` r
tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                   max_n = 12)
plot(tab)
```
