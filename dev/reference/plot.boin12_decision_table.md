# Plot the Desirability Score Table of the BOIN12 Design

Draw the table produced by
[`boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md)
as one panel per number of patients. Within a panel, each cell is a pair
of numbers of responses and DLTs, shaded by the desirability of the dose
and labeled with it.

## Usage

``` r
# S3 method for class 'boin12_decision_table'
plot(
  x,
  n = NULL,
  value = c("score", "desirability"),
  text_size = 1,
  colors = NULL,
  digits = 2,
  ...
)
```

## Arguments

- x:

  An object of class `boin12_decision_table`.

- n:

  Integer vector or `NULL`. Numbers of patients to draw. Defaults to
  every number in the table but 0, whose score is given below the
  figure.

- value:

  Character scalar. `"score"` (the default) for the rank-based
  desirability score, or `"desirability"` for the posterior probability
  that the utility of the dose exceeds the benchmark.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Character vector of three colors, with names `"low"` and `"high"`, the
  ends of the scale, and `"inadmissible"`. Defaults to shades of blue,
  and gray for an inadmissible dose.

- digits:

  Integer scalar. Number of decimal places of the labels for
  `value = "desirability"`. Defaults to 2.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

A cell labeled `"E"` marks counts that make the dose inadmissible, as in
[`print.boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin12_decision_table.md)
and in Table 3 of Lin et al. (2020). When `psi00 + psi11` is not 100,
the desirability also depends on the number of patients with both a DLT
and a response, and every such number has a panel of its own; choose one
number of patients through `n` to keep the figure readable.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## References

Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
optimal interval phase I/II trial design for utility-based dose finding
in immunotherapy and targeted therapies. JCO Precision Oncology, 4,
1393-1402.
[doi:10.1200/PO.20.00257](https://doi.org/10.1200/PO.20.00257)

## See also

[`boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md),
[`print.boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin12_decision_table.md)

## Examples

``` r
# Table 3 of Lin et al. (2020)
tab <- boin12_decision_table(target = 0.35, target_resp = 0.25)
plot(tab)


plot(tab, n = 6, value = "desirability")
```
