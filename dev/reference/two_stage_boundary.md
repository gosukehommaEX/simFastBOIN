# Stopping Boundaries of Stage 2 of the Two-Stage BF-BOIN-ET Design

Find the numbers of responses and DLTs at which a dose of Stage 2 is
stopped for futility or for efficacy in the seamless two-stage design of
Takeda et al. (2026). The boundaries are those of the Bayesian optimal
phase II design with futility and efficacy stopping (BOP2-FE, Xu et al.,
2025) for a response and a DLT monitored together. They have the highest
power among those that keep the type I error rate.

## Usage

``` r
two_stage_boundary(
  h0,
  h1,
  looks = c(24, 30, 36, 42, 48),
  type1_error = 0.1,
  lambda = seq(0, 1, by = 0.01),
  gamma = seq(0.01, 1, by = 0.01),
  eta = seq(0.01, 3, by = 0.01),
  prior = h0
)
```

## Arguments

- h0, h1:

  Numeric vectors of length 4. Probabilities of the four outcomes of a
  patient under the null and under the alternative hypothesis, in the
  order response with DLT, response without DLT, DLT without response,
  and neither. Each vector must sum to 1.

- looks:

  Integer vector. Numbers of patients at a dose, from both stages, at
  which its data are examined, in increasing order. The last one is the
  maximum number of patients at the dose. Defaults to
  `c(24, 30, 36, 42, 48)`.

- type1_error:

  Numeric scalar. Highest type I error rate allowed. Defaults to 0.10.

- lambda, gamma, eta:

  Numeric vectors. Values of the three tuning parameters to be searched,
  see Details. A single value of each gives the boundaries of these
  values when they keep the type I error rate. Default to the ranges of
  Takeda et al. (2026) in steps of 0.01.

- prior:

  Numeric vector of length 4. Parameters of the Dirichlet prior
  distribution of the four probabilities, in the order of `h0`. Defaults
  to `h0`, which carries the information of one patient.

## Value

An object of class `two_stage_boundary`, which is a list with components

- boundary:

  Data frame with one row per look: the number of patients `n`, and the
  boundaries `futility_resp` (stop for futility with at most so many
  responses), `futility_tox` (or with at least so many DLTs),
  `efficacy_resp` (stop for efficacy with at least so many responses)
  and `efficacy_tox` (and at most so many DLTs). A boundary that no
  number of patients can reach is -1 or `n + 1`.

- lambda, gamma, eta:

  The tuning parameters found.

- oc:

  Matrix with one row per hypothesis: the probability of claiming
  efficacy (the type I error rate and the power), the probabilities of
  stopping for futility and for efficacy before the last look, and the
  expected number of patients.

- h0, h1, type1_error, prior:

  The arguments.

- call:

  The matched call.

## Details

Let \\\phi_1\\ be the response rate and \\\phi_2\\ the DLT rate under
`h0`. After \\n\\ of at most \\N\\ patients the dose is stopped for
futility when the posterior probability of a response rate above
\\\phi_1\\ or that of a DLT rate below \\\phi_2\\ is less than \\C_F(n)
= \lambda (n / N)^\gamma\\. It is stopped for efficacy when both are at
least \\C_E(n) = 1 - (1 - \lambda) (n / N)^\eta\\. At the last look both
limits are \\\lambda\\, so that either efficacy is claimed or not.

Takeda et al. (2026) and the 'BOP2FE' package estimate the type I error
rate and the power by simulation. They are computed exactly here from
the joint distribution of the numbers of responses and DLTs at the
looks, so that the result does not depend on a random seed. The search
uses that the claims of efficacy become rarer with a larger `lambda`, a
smaller `gamma` or a larger `eta`. When several values have the same
highest power, the smallest `lambda` is returned, then the smallest
`gamma` and the smallest `eta`.

The error rate and the power are those of a dose studied alone from the
first patient on. In the two-stage design the doses are selected with
the data of Stage 1, and the operating characteristics of the whole
trial come from
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md).

## References

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
two-stage phase I/II trial design with backfill and joint monitoring for
dose optimization. Pharmaceutical Statistics, 25, e70092.
[doi:10.1002/pst.70092](https://doi.org/10.1002/pst.70092)

Xu, X., Hashimoto, A., Yimer, B. B. and Takeda, K. (2026). BOP2-FE:
Bayesian optimal phase II design with futility and efficacy-stopping
boundaries. Journal of Biopharmaceutical Statistics, 36(5), 1100-1117.
[doi:10.1080/10543406.2025.2558142](https://doi.org/10.1080/10543406.2025.2558142)

## See also

[`plot.two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.two_stage_boundary.md),
[`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)

## Examples

``` r
# Looks of the sensitivity analysis of Takeda et al. (2026)
two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
  looks = c(18, 24, 30, 36)
)
#> Futility and efficacy boundaries of Stage 2
#>   response / DLT rate, null        : 0.25 / 0.4
#>   response / DLT rate, alternative : 0.5 / 0.2
#>   lambda / gamma / eta             : 0.63 / 0.86 / 1.51
#>   type I error rate / power        : 0.099 / 0.978
#>   expected patients, null / alt.   : 23.5 / 21
#> 
#> Number of patients at the dose (columns):
#>                               18 24 30 36
#> futility if # of responses <=  3  5  7 10
#>   or # of DLTs >=              9 11 12 14
#> efficacy if # of responses >=  7  9 10 11
#>   and # of DLTs <=             4  7 10 13
```
