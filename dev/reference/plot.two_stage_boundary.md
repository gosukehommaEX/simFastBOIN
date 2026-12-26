# Plot the Stopping Boundaries of Stage 2

Draw the boundaries found by
[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md)
in two panels, one for the responses and one for the DLTs. Each bar is a
look at the data, split into the counts that stop the dose for futility,
that continue and that stop it for efficacy.

## Usage

``` r
# S3 method for class 'two_stage_boundary'
plot(x, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `two_stage_boundary`.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Defaults to 1.

- colors:

  Named character vector of three colors, with names `"efficacy"`,
  `"continue"` and `"futility"`. Defaults to the green and the red of
  [`plot.boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_decision_table.md),
  with gray between them.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

The dose stops for futility when either count lies in its futility
region, and for efficacy only when both lie in their efficacy regions.
In the trials of
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)
a stop for efficacy also needs the higher utility of the two doses. A
boundary that no number of patients can reach has no region.

The labels give the boundaries, so the figure does not rely on color
alone. They become smaller with the number of looks; enlarge the figure
when they are hard to read.

A region too low for its label is drawn without it; the print method
gives every limit.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md),
[`print.two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.two_stage_boundary.md)

## Examples

``` r
bd <- two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
  looks = c(18, 24, 30, 36)
)
plot(bd)
```
