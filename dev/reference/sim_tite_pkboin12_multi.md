# Operating Characteristics of the TITE-PKBOIN-12 Design Across Scenarios

Run
[`sim_tite_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md)
for several scenarios of DLT and response probabilities and mean
pharmacokinetic (PK) values with the same design and collect the results
in one table.

## Usage

``` r
sim_tite_pkboin12_multi(
  target,
  target_resp,
  scenarios,
  pk_target,
  n_cohort,
  cohort_size,
  window,
  accrual_rate,
  resp_window = window,
  accrual = c("uniform", "exponential", "fixed"),
  event_time = c("weibull", "uniform"),
  late_fraction = 0.5,
  resp_late_fraction = 0.5,
  min_completed_share = 0.5,
  pending_estimate = c("conditional", "marginal"),
  n_trials = 10000,
  start_dose = 1,
  n_earlystop = NULL,
  n_earlystop_rule = c("with_stay", "simple"),
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.9,
  psi00 = 40,
  psi11 = 60,
  benchmark_weight = 0.5,
  utility_prior = c(1, 1),
  n_star = 6,
  n_explore = 9,
  tie_break = c("higher", "random"),
  pk_low = NULL,
  cutoff_eli_pk = 0.95,
  n_eli_pk = 6,
  pk_cv = 0.25,
  pk_effect = 1,
  resp_cor = 0,
  est_method = c("posterior_mean", "observed", "tail_probability"),
  pk_min_rule = c("closest", "closest_below"),
  keep_trials = FALSE,
  verbose = FALSE,
  seed = 123,
  paired = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Highest acceptable DLT probability, called phi_T by
  Lin et al. (2020). It is the target of the BOIN boundaries `lambda_e`
  and `lambda_d`, of the admissibility of a dose and of the MTD that
  bounds the OBD. Lin et al. recommend a value slightly above the target
  of a design that only considers toxicity, for example 0.35 instead of
  0.30.

- target_resp:

  Numeric scalar. Lowest acceptable response probability, phi_E. Note
  that this is a lower limit, as in
  [`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md),
  whereas the `target_resp` of
  [`sim_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md)
  is a target.

- scenarios:

  List of scenarios. Each element is a list with the components
  `p_true`, `p_resp` and `pk_true`, and optionally `name`. Names of the
  list are used when `name` is absent. All scenarios must have the same
  number of doses.

- pk_target:

  Numeric scalar. Target of the mean PK value, the lowest mean at which
  the drug is expected to work.

- n_cohort:

  Integer scalar. Number of cohorts in a trial.

- cohort_size:

  Integer scalar or vector. Number of patients per cohort. A scalar is
  used for every cohort; a shorter vector is padded with its last
  element.

- window:

  Numeric scalar. Length of the DLT assessment window.

- accrual_rate:

  Numeric scalar. Average number of patients arriving per unit of time,
  in the same unit as `window`.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

- accrual:

  Character scalar. Distribution of the times between arrivals:
  `"uniform"` (the default) on `(0, 2 / accrual_rate)`, `"exponential"`
  for a Poisson process, or `"fixed"` for arrivals exactly
  `1 / accrual_rate` apart.

- event_time:

  Character scalar. Distribution of the times to DLT and to response:
  `"weibull"` (the default), with the share of the events in the second
  half of the window set by `late_fraction` and `resp_late_fraction`, or
  `"uniform"` over the window. With `"weibull"` the probabilities must
  be below 1.

- late_fraction:

  Numeric scalar strictly between 0 and 1. Share of the DLTs that occur
  in the second half of the DLT window under the Weibull distribution.
  Defaults to 0.5.

- resp_late_fraction:

  Numeric scalar strictly between 0 and 1. The same for the responses.
  Defaults to 0.5.

- min_completed_share:

  Numeric scalar from 0 to 1. Share of the patients at the current dose
  who must have finished both assessments before the next decision; the
  decision, and the accrual, wait until then. Defaults to 0.5, the rule
  of Zhou et al. (2022), who suspend the accrual when more than half of
  the patients at the current dose have a pending outcome. With 1 every
  decision waits for all the outcomes, as in BOIN12.

- pending_estimate:

  Character scalar. Value that replaces a pending outcome Y in the
  quasi-binomial likelihood: `"conditional"` (the default), the
  probability of the event given that it has not occurred during the
  time followed, `pi_hat * (1 - w) / (1 - pi_hat * w)`, with `w` the
  fraction of the window followed, as in Equation (11) of Zhou et al.
  (2022); or `"marginal"`, the estimate `pi_hat` itself, which
  reproduces the desirabilities of Table S.3 of their Supplement. See
  Details.

- n_trials:

  Integer scalar. Number of trials to simulate. Defaults to 10000.

- start_dose:

  Integer scalar. Dose level of the first cohort. Defaults to 1.

- n_earlystop:

  Integer scalar or `NULL`. Number of patients at the current dose that
  ends the trial when the next cohort would stay there (see
  `n_earlystop_rule`). Defaults to `NULL`, which runs every trial to the
  maximum sample size, as in Lin et al. (2020).

- n_earlystop_rule:

  Character scalar. `"with_stay"` (the default) ends the trial at
  `n_earlystop` only when the next cohort would stay at the current
  dose, as in the example of Zhou et al. (2022); `"simple"` ends it in
  any case.

- p_saf, p_tox:

  Numeric scalars or `NULL`. Highest DLT probability deemed
  subtherapeutic and lowest deemed overly toxic, which give the BOIN
  boundaries. Default to `0.6 * target` and `1.4 * target`.

- cutoff_eli:

  Numeric scalar. A dose is inadmissible, together with every higher
  dose, when the posterior probability that its DLT rate exceeds
  `target` is at least this cutoff. Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A dose is inadmissible when the posterior probability
  that its response rate is below `target_resp` is at least this cutoff.
  Defaults to 0.90.

- psi00, psi11:

  Numeric scalars from 0 to 100. Utility of a patient without DLT and
  without response, and with both. The utility of a response without DLT
  is 100 and that of a DLT without response is 0. Default to 40 and 60,
  the example of Lin et al. (2020).

- benchmark_weight:

  Numeric scalar above 0 and at most 1. The utility benchmark is
  `benchmark_weight * u_low + (1 - benchmark_weight) * 100`, where
  `u_low` is the expected utility of a dose whose DLT and response
  probabilities are `target` and `target_resp`, the two outcomes being
  independent. Defaults to 0.5, the benchmark of Lin et al. (2020); Lu
  et al. (2025) use 0.6.

- utility_prior:

  Numeric vector of two positive numbers. Beta prior of the utility of a
  dose divided by 100. Defaults to `c(1, 1)`.

- n_star:

  Integer scalar. Number of patients at the current dose from which a
  DLT rate between the two boundaries no longer allows an escalation.
  Defaults to 6.

- n_explore:

  Integer scalar. Number of patients at the current dose from which an
  untried next higher dose is explored when the DLT rate is below the
  de-escalation boundary. Defaults to 9.

- tie_break:

  Character scalar. Choice between admissible doses with the same
  desirability: `"higher"` (the default) takes the highest of them,
  `"random"` takes one at random.

- pk_low:

  Numeric scalar or `NULL`. Inadequate mean PK value, below `pk_target`.
  Its midpoint with `pk_target` is the cutoff of the mean PK value
  observed at a dose. Defaults to `NULL`, which means `0.6 * pk_target`
  as in Sun and Tu (2025).

- cutoff_eli_pk:

  Numeric scalar. Cutoff of the PK exclusion rule. Defaults to 0.95.

- n_eli_pk:

  Integer scalar, at least 2. Number of patients at the current dose
  from which the PK exclusion rule applies. Defaults to 6.

- pk_cv:

  Numeric scalar. Coefficient of variation of the PK values of the
  patients at a dose, in the simulated data. Defaults to 0.25. With 0
  every patient has the mean of the dose.

- pk_effect:

  Numeric scalar. Effect of the PK value of a patient on the DLT and
  response probabilities, in the simulated data; see Details. Defaults
  to 1; with 0 the probabilities are those of the dose.

- resp_cor:

  Numeric scalar between -1 and 1. Correlation of the Gaussian copula
  that links the DLT and the response of a patient, given the PK value,
  and their times. Defaults to 0.

- est_method:

  Character scalar. Estimate of the utility of a dose:
  `"posterior_mean"` (the default), the posterior mean of the
  quasi-binomial model given in Section 4 of the Supplement of Lin et
  al. (2020); `"observed"`, the observed mean utility, which the example
  of Section 6 of that Supplement reports; or `"tail_probability"`, the
  desirability used during the trial, which the 'escalation' package
  uses.

- pk_min_rule:

  Character scalar. Lowest dose of the selection: `"closest"` (the
  default), the dose whose isotonic mean PK value is closest to
  `pk_target`, as Sun and Tu (2025) write; or `"closest_below"`, the
  closest among the doses whose isotonic mean is below `pk_target`, or
  the lowest dose tried when there is none, as in the program of the
  authors.

- keep_trials:

  Logical scalar. Keep the simulated trials and the selected OBDs in the
  result. Defaults to `FALSE`.

- verbose:

  Logical scalar. Report progress with messages. Defaults to `FALSE`.

- seed:

  Integer scalar or `NULL`. Random seed. The state of the calling
  session is restored on exit. Defaults to 123.

- paired:

  Logical scalar. Give each simulated patient the same latent outcomes
  whatever the design, so that designs simulated with the same `seed`
  can be compared with few trials, see
  [`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md).
  Defaults to `FALSE`.

## Value

An object of class `boin12_oc_multi`, as returned by
[`sim_pkboin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12_multi.md).
The average trial duration of each scenario is the component `duration`
of its element of `results`.

## Details

Every scenario is simulated with the same `seed`, so that a scenario
simulated here matches the same scenario simulated on its own with
[`sim_tite_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md).

## References

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. Pharmaceutical Statistics, 24(1), e2444.
[doi:10.1002/pst.2444](https://doi.org/10.1002/pst.2444)

## See also

[`sim_tite_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md),
[`sim_pkboin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12_multi.md)

## Examples

``` r
# Scenarios 5 and 7 of Sun and Tu (2025)
scenarios <- list(
  "Scenario 5" = list(p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
                      p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
                      pk_true = c(1000, 2000, 4000, 6000, 7500, 9000)),
  "Scenario 7" = list(p_true = c(0.10, 0.15, 0.21, 0.24, 0.27, 0.30),
                      p_resp = c(0.30, 0.40, 0.55, 0.55, 0.55, 0.55),
                      pk_true = c(2000, 4000, 6000, 6500, 7000, 7500))
)
oc <- sim_tite_pkboin12_multi(
  target = 0.35, target_resp = 0.25, scenarios = scenarios,
  pk_target = 6000,
  n_cohort = 15, cohort_size = 3, window = 30, resp_window = 60,
  accrual_rate = 3 / 30, event_time = "uniform", n_trials = 200,
  seed = 1
)
oc
#> TITE-PKBOIN-12 operating characteristics across 2 scenarios
#>   DLT limit            : 0.35
#>   response limit       : 0.25
#>   trials each          : 200
#>   max sample size      : 45
#>   PK target / cutoff   : 6000 / 4800
#>   ties                 : higher
#>   OBD selection        : utility by posterior_mean
#>   lowest candidate     : mean PK value closest to the target
#> 
#>    Scenario                   Item    DL1    DL2    DL3    DL4    DL5    DL6
#>  Scenario 5      True DLT rate (%)    3.0    5.0   10.0   20.0   30.0   45.0
#>             True response rate (%)   10.0   30.0   45.0   55.0   55.0   55.0
#>                 True mean PK value 1000.0 2000.0 4000.0 6000.0 7500.0 9000.0
#>                   OBD selected (%)    0.0    0.5    6.0   74.0   18.0    1.5
#>                   Patients treated    3.5    6.7   12.8   14.4    6.0    1.6
#>                  Patients with DLT    0.1    0.3    1.3    2.8    1.8    0.8
#>             Patients with response    0.4    2.0    5.9    8.1    3.2    0.9
#>  Scenario 7      True DLT rate (%)   10.0   15.0   21.0   24.0   27.0   30.0
#>             True response rate (%)   30.0   40.0   55.0   55.0   55.0   55.0
#>                 True mean PK value 2000.0 4000.0 6000.0 6500.0 7000.0 7500.0
#>                   OBD selected (%)    0.5    4.5   49.0   29.0   14.5    2.5
#>                   Patients treated    6.5   10.4   15.1    8.2    3.4    1.3
#>                  Patients with DLT    0.7    1.5    3.0    1.9    0.8    0.4
#>             Patients with response    2.0    4.2    8.6    4.5    1.8    0.7
#>  Total / No OBD
#>                
#>                
#>                
#>             0.0
#>            45.0
#>             7.0
#>            20.5
#>                
#>                
#>                
#>             0.0
#>            45.0
#>             8.3
#>            21.9
sapply(oc$results, function(r) r$duration)
#> Scenario 5 Scenario 7 
#>   661.4244   636.3765 
```
