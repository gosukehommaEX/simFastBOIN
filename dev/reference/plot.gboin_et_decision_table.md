# Plot the Decision Table of the gBOIN-ET Design

Draw the limits of
[`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md)
as one bar per number of patients, with one panel for the toxicity and
one for the efficacy.

## Usage

``` r
# S3 method for class 'gboin_et_decision_table'
plot(x, cohort_size = NULL, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `gboin_et_decision_table`.

- cohort_size:

  Integer scalar or `NULL`. When supplied, only the numbers of patients
  that are multiples of `cohort_size` are drawn.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of six colors, with names `"tox_low"`,
  `"tox_middle"`, `"tox_high"`, `"resp_low"`, `"resp_high"` and
  `"excluded"`.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

The regions meet at the limits of the total scores, the attribute
`"limits"` of `x`, and the labels give the totals that the scores can
give, the columns of `x`. The legend reads from the toxicity to the
efficacy: the decision takes one region of each panel.

A region too low for its label is drawn without it; the print method
gives every limit.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md),
[`print.gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.gboin_et_decision_table.md)

## Examples

``` r
tab <- gboin_et_decision_table(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 12
)
plot(tab, cohort_size = 3)
```
