# Simulate iBOIN-ET Trials

Run the iBOIN-ET design of Zhao, Liu and Takeda (2023), the BOIN-ET
design with prior information on the DLT and response probabilities,
over many simulated trials and return the patient, DLT and response
counts at every dose. This is the simulation engine behind
[`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md).

## Usage

``` r
iboin_et_simulate(
  target,
  target_resp,
  p_true,
  p_resp,
  skeleton,
  skeleton_resp,
  prior_ess,
  n_cohort,
  cohort_size,
  method = c("joint", "marginal"),
  robust = FALSE,
  n_trials = 10000,
  start_dose = 1,
  n_earlystop = NULL,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  cutoff_eli = 0.9,
  cutoff_eli_resp = 0.9,
  p_eli = NULL,
  p_eli_resp = NULL,
  resp_cor = 0.2,
  resp_cor_type = c("copula", "binary"),
  seed = 123,
  paired = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.30.

- target_resp:

  Numeric scalar. Target response probability, for example 0.50.

- p_true:

  Numeric vector of the same length as `skeleton`. True DLT probability
  at each dose level, in increasing dose order.

- p_resp:

  Numeric vector of the same length as `p_true`. True response
  probability at each dose level.

- skeleton:

  Numeric vector. Prior DLT probability at each dose, strictly between 0
  and 1.

- skeleton_resp:

  Numeric vector of the same length as `skeleton`. Prior response
  probability at each dose, strictly between 0 and 1.

- prior_ess:

  Whole number or vector of whole numbers, one per dose. Prior effective
  sample size. A value of 0 gives the boundaries of the BOIN-ET design
  at that dose.

- n_cohort:

  Integer scalar. Number of cohorts in a trial.

- cohort_size:

  Integer scalar or vector. Number of patients per cohort. A scalar is
  used for every cohort. A vector shorter than `n_cohort` is padded with
  its last element and a longer one is truncated.

- method:

  Character scalar. `"joint"` (the default) for the J-iBOIN-ET design,
  whose boundaries minimize the joint probability of an incorrect
  decision, or `"marginal"` for the M-iBOIN-ET design, whose boundaries
  minimize the probabilities of an incorrect decision for toxicity and
  for efficacy separately.

- robust:

  Logical scalar. Use the robust prior of the article: when the number
  of the prior OBD is at least half the number of doses, the doses above
  it get a prior effective sample size of 0. Defaults to `FALSE`.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- start_dose:

  Integer scalar. Dose level for the first cohort. Defaults to 1.

- n_earlystop:

  Integer scalar or `NULL`. The trial stops once this many patients have
  been treated at any dose. Defaults to `NULL`, the maximum sample size,
  which is the default of the 'boinet' package.

- p_saf:

  Numeric scalar or `NULL`. Highest DLT probability deemed
  subtherapeutic. Defaults to `0.1 * target`.

- p_tox:

  Numeric scalar or `NULL`. Lowest DLT probability deemed overly toxic.
  Defaults to `1.4 * target`.

- p_saf_resp:

  Numeric scalar or `NULL`. Highest response probability deemed
  subtherapeutic. Defaults to `0.6 * target_resp`.

- cutoff_eli:

  Numeric scalar. A dose is excluded for its DLT data when the posterior
  probability that its DLT probability exceeds `p_eli` is above this
  value. Defaults to 0.90, the value of the article.

- cutoff_eli_resp:

  Numeric scalar. A dose is excluded for its response data when the
  posterior probability that its response probability is below
  `p_eli_resp` is above this value. Defaults to 0.90, the value of the
  article; see the details for its consequences.

- p_eli:

  Numeric scalar or `NULL`. DLT probability used by the exclusion rule.
  Defaults to `target`.

- p_eli_resp:

  Numeric scalar or `NULL`. Response probability used by the exclusion
  rule. Defaults to `target_resp`.

- resp_cor:

  Numeric scalar strictly between -1 and 1. Correlation between the DLT
  and the response of a patient. Defaults to 0.2, the default of the
  'boinet' package.

- resp_cor_type:

  Character scalar. How `resp_cor` links the two outcomes: `"copula"`
  (the default) uses it as the correlation of a Gaussian copula, which
  is how the 'boinet' package generates its data; `"binary"` uses it as
  the correlation of the two binary outcomes, as in the simulations of
  Takeda et al. (2018).

- seed:

  Integer scalar or `NULL`. Random seed. When `NULL` the current state
  of the random number generator is used. The state of the calling
  session is restored on exit. Defaults to 123.

- paired:

  Logical scalar. Give each simulated patient the same latent outcomes
  whatever the design, so that designs simulated with the same `seed`
  can be compared with few trials, see
  [`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md).
  Defaults to `FALSE`.

## Value

An object of class `boin_et_trials` with the components described in
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md).
The component `design` is `"J-iBOIN-ET"` or `"M-iBOIN-ET"`, and
`boundary` is the
[`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md)
object used.

## Details

The trial runs as described in
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md),
with the boundaries of
[`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md)
for the current dose and the number of patients treated there. With the
same seed and the same exclusion rules, a prior effective sample size of
0 at every dose gives the trials of
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md)
one by one.

The defaults of the exclusion rules are those of Section 2.2.4 of Zhao
et al. (2023), which differ from the defaults of
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md):
a dose is excluded when the posterior probability of a DLT probability
below `target`, or that of a response probability above `target_resp`,
is below 0.10, under uniform priors. With `target_resp = 0.50`, a dose
without response among its first 3 patients is excluded for its response
data, because the posterior probability is \\0.5^4 = 0.0625\\. In the
ten scenarios of the article, about 30 to 70 percent of the trials of
the joint design then end without an optimal dose. The operating
characteristics in Table 3 of the article do not show this. They agree
with simulations without exclusion rules, apart from Scenarios 2 and 3
and from the trials without an optimal dose of the joint design in
Scenario 7. All of them agree with a rule that the article does not
describe: a trial ends when the posterior probability of a DLT
probability below 0.30 at the lowest dose is below about 0.2 while this
is the current dose. `cutoff_eli_resp = 0.99`, the default of
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md),
makes the rule for the response data less strict.
`inst/reproduce/reproduce_Zhao2023.R` compares the two settings with the
article.

## References

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
information to improve dose optimization design with toxicity and
efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
[doi:10.1002/pst.2281](https://doi.org/10.1002/pst.2281)

## See also

[`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md),
[`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md),
[`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md)

## Examples

``` r
# Scenario 1 of Zhao, Liu and Takeda (2023)
trials <- iboin_et_simulate(
  target = 0.30, target_resp = 0.50,
  p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
  p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70),
  skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
  skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
  prior_ess = 5, n_cohort = 10, cohort_size = 3, n_trials = 200,
  cutoff_eli_resp = 0.99, seed = 123
)
trials
#> Simulated J-iBOIN-ET trials
#>   trials               : 200
#>   doses                : 5
#>   target DLT rate      : 0.3
#>   target response rate : 0.5
#>   cohorts              : 10 of size 3
#>   max sample size      : 30
#> 
#> Average per trial:
#>                     DL1   DL2   DL3  DL4  DL5
#> Patients treated   4.14 12.49 12.03 0.57 0.04
#> DLTs observed      0.16  1.75  3.77 0.30 0.03
#> Responses observed 0.76  4.39  6.13 0.35 0.04
#> 
#> Stopping reason (%):
#> 
#>              max_cohorts       no_admissible_dose no_lower_admissible_dose 
#>                     95.0                      4.5                      0.5 
```
