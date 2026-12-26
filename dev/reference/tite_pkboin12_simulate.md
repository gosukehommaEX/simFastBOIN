# Simulate TITE-PKBOIN-12 Trials

Simulate trials of the TITE-PKBOIN-12 design of Sun and Tu (2025), the
time-to-event version of PKBOIN-12, in which patients arrive over time
and the decisions use the DLTs and responses still pending as in
TITE-BOIN12 (Zhou et al., 2022). The pharmacokinetic (PK) value of a
patient is known at the next decision. This is the simulation engine
behind
[`sim_tite_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md).

## Usage

``` r
tite_pkboin12_simulate(
  target,
  target_resp,
  p_true,
  p_resp,
  pk_true,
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

- p_true:

  Numeric vector. True DLT probability at each dose.

- p_resp:

  Numeric vector. True response probability at each dose.

- pk_true:

  Numeric vector. True mean PK value at each dose, positive and in
  non-decreasing order.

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

An object of class `boin12_trials`, as returned by
[`pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md),
with `design` set to `"TITE-PKBOIN-12"` and one more component

- duration:

  Numeric vector of the duration of each trial: the time at which every
  patient has finished both assessments, or the time of the decision
  that stopped the trial early.

The DLTs and responses are the final outcomes of all the patients.

## Details

The arrivals, the waiting time of a decision and the estimates from the
pending outcomes are those of
[`tite_boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_simulate.md),
and the decisions follow the rules of
[`pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md)
with the estimate `pi_hat` of the DLT probability in the place of the
DLT rate. The one difference from TITE-BOIN12 is in the exclusion rules
for the DLTs and the responses. As Sun and Tu (2025) write, they use the
posterior given `pi_hat` and all the `n` patients treated at the dose,
Beta(1 + `n * pi_hat`, 1 + `n * (1 - pi_hat)`), instead of the
approximated likelihood.

Table 1 of the article and the program of the authors exclude a dose for
its DLTs at whole numbers of DLTs instead, for example 3 DLTs in 3
patients with a limit of 0.35. While patients are under assessment the
estimate `n * pi_hat` is not a whole number, and the formula of the
article, which is used here, can exclude a dose earlier than Table 1:
with 2 DLTs in 3 patients, for example, as long as the third one has
been followed for less than about 40 percent of the window.

Two more rules are not in the article. The exclusions for the DLTs and
the responses are evaluated anew at every decision, so that a dose can
become admissible again when its patients complete the assessment,
whereas the program of the authors keeps them; the exclusion for the PK
values is kept. And that exclusion is applied before the design explores
an untried higher dose, whereas the program explores first. Both matter
little.

Given that a DLT or a response occurs, its time has the same
distribution for all the patients of a dose, set by `event_time`,
`late_fraction` and `resp_late_fraction`. Sun and Tu (2025) use uniform
times, `event_time = "uniform"`.

With `min_completed_share = 1` and `accrual = "fixed"` the trials are
those of
[`pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md)
with the same seed.

## References

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. Pharmaceutical Statistics, 24(2), e2444.
[doi:10.1002/pst.2444](https://doi.org/10.1002/pst.2444)

Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
(2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
optimal biological dose with late-onset toxicity and efficacy.
Statistics in Medicine, 41(11), 1918-1931.
[doi:10.1002/sim.9337](https://doi.org/10.1002/sim.9337)

## See also

[`sim_tite_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md),
[`pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md),
[`pkboin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_select_obd.md),
[`tite_boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_simulate.md)

## Examples

``` r
# Scenario 5 of Sun and Tu (2025), windows of 30 and 60 days and three
# patients a month
trials <- tite_pkboin12_simulate(
  target = 0.35, target_resp = 0.25,
  p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
  p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
  pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
  n_cohort = 15, cohort_size = 3, window = 30, resp_window = 60,
  accrual_rate = 3 / 30, event_time = "uniform", n_trials = 200,
  seed = 123
)
trials
#> Simulated TITE-PKBOIN-12 trials
#>   trials               : 200
#>   doses                : 6
#>   DLT limit            : 0.35
#>   response limit       : 0.25
#>   PK target / cutoff   : 6000 / 4800
#>   cohorts              : 15 of size 3
#>   max sample size      : 45
#> 
#> Average per trial:
#>                     DL1  DL2   DL3   DL4  DL5  DL6
#> Patients treated   3.39 5.85 13.06 14.80 6.06 1.70
#> DLTs observed      0.04 0.26  1.21  2.96 1.97 0.82
#> Responses observed 0.32 1.65  5.84  8.13 3.34 0.91
#> 
#> Stopping reason (%):
#> 
#>        max_cohorts no_admissible_dose 
#>                 99                  1 
#> 
#> Average trial duration: 657.2
summary(trials$duration)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   404.5   629.0   660.6   657.2   686.4   774.7 
```
