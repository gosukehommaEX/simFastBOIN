# Cutoffs of the PoP Design from a Loss Function

Compute the two cutoffs of the predictive Bayes factor that the PoP
design of Fu, Zhou and Lee (2025) uses, for the transition to another
dose and for the exclusion of doses, from the losses of wrong decisions.

## Usage

``` r
pop_cutoff(b1 = 0.2, b2 = 2/3, b3 = 1/6)
```

## Arguments

- b1:

  Numeric scalar. Loss of a transition from a dose that is the MTD.
  Defaults to 0.2.

- b2:

  Numeric scalar. Loss of a stay at a dose that is not the MTD. Defaults
  to 2 / 3.

- b3:

  Numeric scalar. Loss of a transition without exclusion from a dose
  that is not the MTD. Defaults to 1 / 6.

## Value

A named numeric vector with the elements

- transition:

  The cutoff \\(b_2 - b_3) / b_1\\ below which the dose changes.

- exclusion:

  The cutoff \\b_3 / (1 - b_1)\\ below which doses are excluded.

## Details

There are three decisions at a dose: stay, change the dose, or change
the dose and exclude the current one. If the current dose is the MTD,
their losses are 0, `b1` and 1. If it is not, they are `b2`, `b3` and 0.
The cutoffs minimize the posterior expected loss when the two hypotheses
have the same prior probability. The losses must satisfy \\0 \< b_2 \<
1\\, \\0 \< b_3 \< b_2 / 2\\ and \\0 \< b_1 \< b_2 (1 - b_3)\\, as in
the article.

The largest possible value of the predictive Bayes factor approaches \\e
= 2.718\\ as the number of patients grows, so a transition cutoff above
\\e\\ leaves no room for a stay at a dose with many patients. A warning
is given in that case. With few patients the largest value is higher,
the more so the lower the target: among the numbers of patients up to 60
it is 4.59 for a target of 0.05, 3.26 for 0.20 and 2.85 for 0.30.

## References

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

## See also

[`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md),
[`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md)

## Examples

``` r
# The cutoffs of the article, 2.5 and 5 / 24
pop_cutoff()
#> transition  exclusion 
#>  2.5000000  0.2083333 

# A larger loss for leaving the MTD makes the design stay more often
pop_cutoff(b1 = 0.3)
#> transition  exclusion 
#>  1.6666667  0.2380952 
```
