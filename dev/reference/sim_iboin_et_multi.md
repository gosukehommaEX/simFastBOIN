# Operating Characteristics of the iBOIN-ET Design in Several Scenarios

Run
[`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md)
for several scenarios of DLT and response probabilities with the same
design and the same prior information, and collect the results in one
table.

## Usage

``` r
sim_iboin_et_multi(
  target,
  target_resp,
  scenarios,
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
  est_method = c("observed", "fp_linear", "fp_logistic"),
  obd_method = c("max_resp", "utility_weighted", "utility_truncated_linear",
    "utility_scoring"),
  min_obd_sample = 6,
  w1 = 0.33,
  w2 = 1.09,
  t_low = NULL,
  t_upp = NULL,
  e_low = NULL,
  e_upp = NULL,
  psi00 = 40,
  psi11 = 60,
  keep_trials = FALSE,
  verbose = FALSE,
  seed = 123,
  paired = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.30.

- target_resp:

  Numeric scalar. Target response probability, for example 0.50.

- scenarios:

  List of scenarios. Each element is a list with the components `p_true`
  and `p_resp`, and optionally `name`. Names of the list are used when
  `name` is absent. All scenarios must have the same number of doses.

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

- est_method:

  Character scalar. Estimator of the response probabilities:
  `"observed"` (the default) for the observed rates, `"fp_logistic"` for
  the logistic regression with fractional polynomials of the article,
  which needs the 'mfp' package, or `"fp_linear"` for the linear
  fractional polynomial of
  [`gboin_et_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_select_obd.md).

- obd_method:

  Character scalar. Selection rule: `"max_resp"` (the default) for the
  admissible dose with the highest estimated response rate up to the
  estimated MTD, or the dose that maximizes the utility
  `"utility_weighted"`, `"utility_truncated_linear"` or
  `"utility_scoring"` among the admissible doses.

- min_obd_sample:

  Integer scalar. Only doses given to at least this many patients can be
  selected. Defaults to 6, the value of the article.

- w1, w2:

  Numeric scalars. Weights of the weighted utility
  `q - w1 * p - w2 * p * (p > p_tox)`, where `p` and `q` are the
  estimated DLT and response rates. Default to 0.33 and 1.09.

- t_low, t_upp:

  Numeric scalars or `NULL`. DLT rates between which the truncated
  linear utility falls from one to zero. Default to `p_saf` and `p_tox`.

- e_low, e_upp:

  Numeric scalars or `NULL`. Response rates between which the truncated
  linear utility rises from zero to one. Default to `p_saf_resp / 2` and
  `target_resp`.

- psi00, psi11:

  Numeric scalars. Scores of the scoring utility for a patient with
  neither DLT nor response and for a patient with both, the scores of a
  response without DLT and of a DLT without response being 100 and 0.
  Default to 40 and 60.

- keep_trials:

  Logical scalar. Keep the simulated trials and the selected OBDs in the
  result. Defaults to `FALSE`.

- verbose:

  Logical scalar. Report progress with messages. Defaults to `FALSE`.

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

An object of class `boin_et_oc_multi`, which is a list with components

- results:

  The result of
  [`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md)
  for every scenario.

- summary_table:

  Data frame with six rows per scenario, as shown by
  [`print.boin_et_oc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.boin_et_oc_multi.md).

- scenario_names:

  The names of the scenarios.

- n_doses:

  The number of doses.

- call:

  The call.

## Details

Every scenario is simulated with the same seed, as in
[`sim_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md).
The prior information belongs to the design and does not change with the
scenario, so that the scenarios show how the design behaves when the
prior information is right and when it is wrong.

## References

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
information to improve dose optimization design with toxicity and
efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
[doi:10.1002/pst.2281](https://doi.org/10.1002/pst.2281)

## See also

[`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md),
[`sim_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md)

## Examples

``` r
# The prior OBD is dose 3; it is the true OBD in the first scenario only
scenarios <- list(
  list(name = "OBD at dose 3",
       p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
       p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70)),
  list(name = "OBD at dose 4",
       p_true = c(0.05, 0.10, 0.15, 0.30, 0.40),
       p_resp = c(0.05, 0.15, 0.25, 0.60, 0.40))
)
sim_iboin_et_multi(
  target = 0.30, target_resp = 0.50, scenarios = scenarios,
  skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
  skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
  prior_ess = 5, n_cohort = 10, cohort_size = 3, n_trials = 300,
  cutoff_eli_resp = 0.99, seed = 123
)
#> J-iBOIN-ET operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.5
#>   trials each          : 300
#>   max sample size      : 30
#>   OBD selection        : max_resp with observed response rates
#> 
#>       Scenario                   Item  DL1  DL2  DL3  DL4  DL5 Total / No OBD
#>  OBD at dose 3      True DLT rate (%)  5.0 15.0 30.0 45.0 55.0               
#>                True response rate (%) 20.0 35.0 50.0 60.0 70.0               
#>                      OBD selected (%)  5.3 38.0 43.0  3.0  0.0           10.7
#>                      Patients treated  4.2 12.6 11.6  0.8  0.0           29.4
#>                     Patients with DLT  0.2  1.8  3.6  0.4  0.0            6.1
#>                Patients with response  0.8  4.5  5.8  0.5  0.0           11.6
#>  OBD at dose 4      True DLT rate (%)  5.0 10.0 15.0 30.0 40.0               
#>                True response rate (%)  5.0 15.0 25.0 60.0 40.0               
#>                      OBD selected (%)  0.3  4.7 24.7 46.3  2.0           22.0
#>                      Patients treated  3.3  5.2 12.4  8.1  0.4           29.4
#>                     Patients with DLT  0.1  0.5  1.8  2.5  0.1            5.1
#>                Patients with response  0.2  0.8  3.2  4.8  0.2            9.1
```
