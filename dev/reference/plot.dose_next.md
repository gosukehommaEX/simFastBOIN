# Plot the Dose for the Next Cohort of a Trial

Draw the doses, or the dose combinations, of a running trial with their
data, the current dose, the dose of the next cohort, the dose for a
backfill patient and the doses excluded, as returned by the functions
listed in
[`print.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.dose_next.md).

## Usage

``` r
# S3 method for class 'dose_next'
plot(x, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `dose_next`.

- text_size:

  Numeric scalar. Multiplier applied to every text size in the figure.
  Use a larger value when the figure is exported at high resolution.
  Defaults to 1.

- colors:

  Named character vector of six colors, with names `"Next"`,
  `"Current"`, `"Backfill"`, `"Excluded"`, `"Treated"` and
  `"Not treated"`. Defaults to the palette of
  [`plot.comb_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.comb_boin_next.md),
  with yellow for the backfill dose.

- ...:

  Further arguments, currently ignored.

## Value

A ggplot2 object, which can be printed, saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or extended with further layers.

## Details

Each cell shows the number of patients with a DLT and the number
treated, for the designs with a response also the number of responses
and the number treated, and the status of the dose in words, so the
figure does not rely on color alone. With graded outcomes the totals of
the scores take the place of the numbers of events. For two drugs the
levels of drug A run up the vertical axis and those of drug B along the
horizontal axis.

Requires the ggplot2 package, which is only suggested by simFastBOIN
rather than required.

## See also

[`print.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.dose_next.md)

## Examples

``` r
patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 50, 60, 70),
  tox_time  = c(NA, NA, NA, NA, 75, NA),
  resp_time = c(NA, 30, NA, 65, 80, NA)
)
x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
                     patients = patients, time = 101, n_doses = 5,
                     window = 30)
plot(x)
```
