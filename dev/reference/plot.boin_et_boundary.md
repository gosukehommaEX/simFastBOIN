# Plot the Boundaries of the BOIN-ET Design

Draw the regions of the observed response rate and the observed DLT rate
in which the BOIN-ET design escalates, stays, de-escalates or chooses
among the neighboring doses.

## Usage

``` r
# S3 method for class 'boin_et_boundary'
plot(x, text_size = 1, colors = NULL, digits = 2, ...)
```

## Arguments

- x:

  An object of class `boin_et_boundary`, from
  [`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md).

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of four colors, with names `"E"`, `"S"`, `"D"`
  and `"E/S/D"`. Defaults to the palette of
  [`plot.boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_et_decision_table.md).

- digits:

  Integer scalar. Number of decimal places of the boundaries on the
  axes. Defaults to 2.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

The boundaries do not depend on the number of patients, so one figure
describes the rule at every sample size, and
[`plot.boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_et_decision_table.md)
shows the counts that fall in each region. The regions also describe the
designs that apply the same boundaries to other quantities than the
observed rates: the estimated rates of TITE-BOIN-ET, the mean normalized
scores of gBOIN-ET and the estimates of these scores in TITE-gBOIN-ET.
The results of
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md),
[`tite_boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_simulate.md),
[`gboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_simulate.md)
and
[`tite_gboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_simulate.md)
hold the boundaries in the component `boundary`; change the titles of
the axes with
[`ggplot2::labs()`](https://ggplot2.tidyverse.org/reference/labs.html).

A rate equal to `lambda1` or `eta1` belongs to the region below, and one
equal to `lambda2` to the region above. The rules that make a dose
inadmissible depend on the number of patients and are not drawn.
Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md),
[`print.boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin_et_boundary.md),
[`plot.boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_et_decision_table.md)

## Examples

``` r
bd <- boin_et_boundary(target = 0.30, target_resp = 0.60)
plot(bd)


# The boundaries on the scale of the gBOIN-ET design
plot(boin_et_boundary(target = 0.47 / 1.5, target_resp = 0.95 / 1.5)) +
  ggplot2::labs(x = "Mean normalized efficacy score",
                y = "Mean normalized toxicity score")
```
