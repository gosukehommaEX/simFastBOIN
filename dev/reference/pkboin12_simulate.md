# Simulate PKBOIN-12 Trials

Simulate trials of the PKBOIN-12 design of Sun and Tu (2025), which adds
a pharmacokinetic (PK) outcome, such as the area under the concentration
curve, to BOIN12 (Lin et al., 2020): the mean PK value observed at a
dose opens or closes lower doses to the next cohort, and a dose with an
inadequate exposure is excluded. Return the patients, DLTs, responses
and mean PK values at every dose. This is the simulation engine behind
[`sim_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md).

## Usage

``` r
pkboin12_simulate(
  target,
  target_resp,
  p_true,
  p_resp,
  pk_true,
  pk_target,
  n_cohort,
  cohort_size,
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
  that links the DLT and the response of a patient, given the PK value.
  Defaults to 0.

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
[`boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_simulate.md),
with `design` set to `"PKBOIN-12"` and two more matrices with one row
per trial and one column per dose:

- pk_mean:

  Mean PK value observed at each dose, `NA` at the doses not tried.

- pk_excluded:

  `TRUE` for the doses excluded by the PK exclusion rule.

The component `boundary` also has `pk_cut`, the cutoff of the mean PK
value, and `stop_reason` can also be `"low_exposure"`, the PK exclusion
rule at the highest dose, which counts as an early stop.

## Details

After each cohort, with `p_hat` the DLT rate at the current dose `d`,
the design works as follows.

1.  Admissible doses: the exclusion rules of
    [`boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_simulate.md)
    for the DLTs and the responses are applied to every dose.

2.  PK exclusion: when at least `n_eli_pk` patients were treated at the
    current dose and the posterior probability that its mean PK value is
    below `pk_target` is above `cutoff_eli_pk`, the lowest dose below
    the current one that is still admissible is excluded for the rest of
    the trial. At the highest dose the trial stops instead, without an
    OBD.

3.  When no dose is admissible, the trial stops without an OBD.

4.  With at least `n_explore` patients at the current dose and `p_hat`
    below the de-escalation boundary, the next higher dose is explored
    when it has not been tried.

5.  Otherwise the next dose is the most desirable admissible dose from
    `d*` to `d + 1` when `p_hat` is at or below the escalation boundary,
    or below the de-escalation boundary with fewer than `n_star`
    patients; from `d*` to `d` when `p_hat` is between the boundaries
    with at least `n_star` patients; and from `d*` to `d - 1` when
    `p_hat` is at or above the de-escalation boundary. Here `d*` is
    `d - 1`, as in BOIN12, unless the mean PK value observed at `d` is
    above the cutoff `(pk_target + pk_low) / 2`. In that case `d*` is
    the lower of `d - 1` and the lowest dose tried whose observed mean
    is above the cutoff, so that a lower dose with an adequate exposure
    can be chosen without passing through the doses in between.

The desirability is that of BOIN12. When none of the doses compared is
admissible, the next lower admissible dose is taken after a DLT rate at
or above the de-escalation boundary, and the nearest admissible dose
otherwise, ties to the lower dose, as in
[`boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_simulate.md);
Sun and Tu (2025) do not describe this case.

The posterior of the mean PK value of a dose is that of a normal mean
restricted to positive values with a flat prior, the variance being
replaced by the sample variance of the patients at the dose. It is the
limit of the prior of Sun and Tu (2025) for a large prior variance.

In the simulated data, as in Section 3.1 of Sun and Tu (2025), the PK
value `r` of a patient at a dose with the true mean `m` has a normal
distribution with mean `m` and standard deviation `pk_cv * m`,
restricted to positive values. The DLT probability of the patient is
`p_true * (1 + pk_effect * (r - m) / m)`, limited to the range from 0 to
1, and the response probability follows from `p_resp` in the same way.
Each patient draws three uniform variates, for the PK value, the DLT and
the response, and with `tie_break = "random"` a decision among tied
doses draws one more after those of the cohort.

## References

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. Pharmaceutical Statistics, 24(2), e2444.
[doi:10.1002/pst.2444](https://doi.org/10.1002/pst.2444)

Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
optimal interval phase I/II trial design for utility-based dose finding
in immunotherapy and targeted therapies. JCO Precision Oncology, 4,
1393-1402.
[doi:10.1200/PO.20.00257](https://doi.org/10.1200/PO.20.00257)

## See also

[`sim_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md),
[`pkboin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_select_obd.md),
[`tite_pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_simulate.md),
[`boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_simulate.md)

## Examples

``` r
# Scenario 5 of Sun and Tu (2025)
pkboin12_simulate(
  target = 0.35, target_resp = 0.25,
  p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
  p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
  pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
  n_cohort = 15, cohort_size = 3, n_trials = 200, seed = 123
)
#> Simulated PKBOIN-12 trials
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
#> Patients treated   3.21 4.77 13.72 13.56 7.38 2.36
#> DLTs observed      0.12 0.21  1.30  2.55 2.10 1.11
#> Responses observed 0.34 1.32  6.30  7.29 4.17 1.32
#> 
#> Stopping reason (%):
#> 
#> max_cohorts 
#>         100 
```
