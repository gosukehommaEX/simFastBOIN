# Plot the Next Subtrial of a BOIN-MC Trial

Draw the dose matrix of
[`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md):
the data of the finished subtrials and the combinations of the next one,
numbered in the order of escalation, as in Figure 1 of Takeda and Kojima
(2026).

## Usage

``` r
# S3 method for class 'boin_mc_next_subtrial'
plot(x, text_size = 1, colors = NULL, ...)
```

## Arguments

- x:

  An object of class `boin_mc_next_subtrial` from
  [`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md).

- text_size:

  Numeric scalar. Multiplier of the text sizes. Defaults to 1.

- colors:

  Character vector of fill colors named `"Start"`, `"Next"`, `"Treated"`
  and `"Not treated"`, or `NULL` for the defaults.

- ...:

  Not used.

## Value

A `ggplot2` object.

## References

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. Statistical Methods in Medical
Research, 35(12), 2597-2614.
[doi:10.1177/09622802261488216](https://doi.org/10.1177/09622802261488216)

## See also

[`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md)

## Examples

``` r
n_pts <- cbind(c(3, 6, 12, 9), 0, 0)
n_tox <- cbind(c(0, 0, 1, 3), 0, 0)
n_resp <- cbind(c(0, 1, 6, 4), 0, 0)
nxt <- boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
                             target_resp = 0.25)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(nxt)
}

```
