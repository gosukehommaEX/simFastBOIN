# Select the Optimal Biological Dose at the End of a BARD Trial

Choose the optimal biological dose (OBD) between the two doses of the
second stage of the BARD design of Zhao et al. (2025), from the numbers
of patients with each outcome at each dose, by both rules of the
article: the difference between the response rates and the utility.

## Usage

``` r
bard_select_obd(
  n_outcome,
  margin = 0.05,
  utility = c(0, 30, 50, 100),
  tox_upper = 0.3,
  resp_lower = 0.2,
  cutoff_tox = 0.9,
  cutoff_resp = 0.95,
  prior_tox = c(1, 1),
  prior_resp = c(1, 1)
)
```

## Arguments

- n_outcome:

  Integer matrix with one row per dose, the lower dose first, and four
  columns, the numbers of patients with the outcomes (no response, DLT),
  (no response, no DLT), (response, DLT) and (response, no DLT) in one
  trial, or an integer array with dimensions trial by dose by outcome
  for several trials. A single row is a second stage with one dose.

- margin:

  Numeric scalar. Non-inferiority margin \\\delta\\ of the response
  rate. The lower dose is selected when its response rate is at most
  this much below that of the higher dose. Defaults to 0.05.

- utility:

  Numeric vector of length four. Utility of the four outcomes, in the
  order of the columns of `n_outcome`. Defaults to `c(0, 30, 50, 100)`,
  the values of the article.

- tox_upper:

  Numeric scalar. Highest acceptable DLT probability, \\\phi_T\\ of the
  article. Defaults to 0.30.

- resp_lower:

  Numeric scalar. Lowest acceptable response probability, \\\phi_E\\ of
  the article. Defaults to 0.20.

- cutoff_tox:

  Numeric scalar. A dose is not admissible when the posterior
  probability of a DLT probability above `tox_upper` is above this
  value. Defaults to 0.90.

- cutoff_resp:

  Numeric scalar. A dose is not admissible when the posterior
  probability of a response probability below `resp_lower` is above this
  value. Defaults to 0.95.

- prior_tox:

  Numeric vector of length two. Beta prior of the DLT probability.
  Defaults to `c(1, 1)`.

- prior_resp:

  Numeric vector of length two. Beta prior of the response probability.
  Defaults to `c(1, 1)`.

## Value

A data frame with one row per trial and columns

- trial:

  Trial index.

- obd_margin:

  Row of the dose selected by the difference between the response rates:
  1 for the lower dose and 2 for the higher one, or `NA` when no dose is
  admissible.

- obd_utility:

  Row of the dose selected by the utility.

- admissible_1, admissible_2:

  Whether each dose is admissible.

- prob_toxic_1, prob_toxic_2:

  Posterior probability of a DLT probability above `tox_upper`, after
  the adjustment described in the details.

- prob_futile_1, prob_futile_2:

  Posterior probability of a response probability below `resp_lower`.

- utility_1, utility_2:

  Posterior mean utility.

## Details

A dose is admissible when it meets both the safety and the efficacy
criterion. When only one dose does, it is the OBD under both rules. When
the lower dose has a higher posterior probability of excessive toxicity
than the higher dose, the two probabilities are made monotone by
isotonic regression first, that is, both are replaced by their mean
weighted by the numbers of patients. The article states neither the
weights nor the priors `prior_tox` and `prior_resp`.

When both doses are admissible, the first rule selects the lower dose if
the response rate of the higher dose exceeds that of the lower dose by
no more than `margin`, and the higher dose otherwise. The formula in the
article has the difference the other way round, which contradicts the
explanation next to it, that the lower dose is selected when its
efficacy is non-inferior, and the published results. The second rule
selects the dose with the larger posterior mean utility, the lower one
among ties. The prior of the four outcome probabilities is a Dirichlet
distribution with parameters 0.25, as in
[`uboin_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_select_obd.md);
the article leaves the parameters open.

## References

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless
Two-Stage Dose Optimization Design Integrating Backfill and Adaptive
Randomization. Clinical Trials, 22(4), 393-404.
[doi:10.1177/17407745251350596](https://doi.org/10.1177/17407745251350596)

## See also

[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md),
[`bard_randomize`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md)

## Examples

``` r
# 20 patients per dose: 6 responses at the lower dose, 8 at the higher one
n_outcome <- rbind(
  low  = c(1, 13, 1, 5),
  high = c(3, 9, 2, 6)
)
bard_select_obd(n_outcome)
#>   trial obd_margin obd_utility admissible_1 admissible_2 prob_toxic_1
#> 1     1          2           2         TRUE         TRUE   0.02712937
#>   prob_toxic_2 prob_futile_1 prob_futile_2 utility_1 utility_2
#> 1    0.3627119     0.1085125    0.01441396  46.90476  48.33333
```
