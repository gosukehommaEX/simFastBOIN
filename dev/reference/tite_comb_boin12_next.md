# Next Dose Combination in a TITE-Comb-BOIN12 Trial

Decide the dose combination of the next cohort of a trial run with the
time-to-event version of the Comb-BOIN12 design (TITE-Comb-BOIN12) of Lu
et al. (2025) from the entry and event times of the patients so far. The
rules are those of
[`sim_tite_comb_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
tite_comb_boin12_next(
  target,
  target_resp,
  patients,
  time,
  n_doses,
  window,
  resp_window = window,
  min_completed_share = 0.5,
  pending_estimate = c("conditional", "marginal"),
  pending_use = c("all", "utility"),
  n_earlystop = NULL,
  n_earlystop_rule = c("with_stay", "simple"),
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.9,
  extrasafe = FALSE,
  offset = 0.05,
  psi00 = 40,
  psi11 = 60,
  benchmark_weight = 0.5,
  utility_prior = c(1, 1),
  n_star = 6,
  tie_break = c("higher", "random"),
  no_candidate = c("nearest", "stop")
)
```

## Arguments

- target:

  Numeric scalar. Highest acceptable DLT probability, phi_T. It is the
  target of the BOIN boundaries `lambda_e` and `lambda_d`, of the
  admissibility of a combination and of the MTD combination that bounds
  the OBD combination.

- target_resp:

  Numeric scalar. Lowest acceptable response probability, phi_E, as in
  [`sim_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md).

- patients:

  Data frame with one row per patient and the columns of
  [`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md),
  with `dose_a` and `dose_b`, the dose levels of drug A and of drug B,
  in the place of `dose`.

- time:

  Numeric scalar. The time of the decision, on the clock of `patients`.

- n_doses:

  Integer vector of length two. Numbers of dose levels of drug A and of
  drug B.

- window:

  Numeric scalar. Length of the DLT assessment window.

- resp_window:

  Numeric scalar. Length of the response assessment window. Defaults to
  `window`.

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

- pending_use:

  Character scalar. Where the pending outcomes count: `"all"` (the
  default), in the estimated DLT rate of the decision, in the
  admissibility and in the utility, as in
  [`tite_boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_simulate.md);
  `"utility"`, only in the quasi-events of the utility, as Sections 2.2
  and 3.1 of Lu et al. (2025) state the rules: the decision uses the
  observed DLT rate (DLTs over patients treated) and the admissibility
  the observed numbers of DLTs and responses, a pending outcome counting
  as no event.

- n_earlystop:

  Integer scalar or `NULL`. Number of patients at the current
  combination that ends the trial when the next cohort would stay there
  (see `n_earlystop_rule`). Defaults to `NULL`, which runs every trial
  to the maximum sample size, as in Lu et al. (2025).

- n_earlystop_rule:

  Character scalar. `"with_stay"` (the default) ends the trial at
  `n_earlystop` only when the next cohort would stay at the current
  combination; `"simple"` ends it in any case.

- p_saf, p_tox:

  Numeric scalars or `NULL`. Highest DLT probability deemed
  subtherapeutic and lowest deemed overly toxic, which give the BOIN
  boundaries. Default to `0.6 * target` and `1.4 * target`.

- cutoff_eli:

  Numeric scalar. A combination is inadmissible, together with every
  combination with at least the same levels of both drugs, when the
  posterior probability that its DLT rate exceeds `target` is at least
  this cutoff. Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A combination is inadmissible when the posterior
  probability that its response rate is below `target_resp` is at least
  this cutoff. Defaults to 0.90.

- extrasafe:

  Logical scalar. Apply the cutoff `cutoff_eli - offset` to the lowest
  combination, as Lu et al. (2025) do with 0.85. Defaults to `FALSE`.

- offset:

  Numeric scalar. Amount by which `cutoff_eli` is lowered at the lowest
  combination when `extrasafe` is `TRUE`. Defaults to 0.05, as in
  [`sim_comb_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md);
  Lu et al. (2025) use 0.10.

- psi00, psi11:

  Numeric scalars from 0 to 100. Utility of a patient without DLT and
  without response, and with both, as in
  [`sim_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md).
  Default to 40 and 60. The utility `pE - wT * pT` of Lu et al. (2025)
  is `psi00 = 100 * wT / (1 + wT)` and `psi11 = 100 / (1 + wT)`; their
  `wT = 0.11` is `psi00 = 9.90991` and `psi11 = 90.09009`.

- benchmark_weight:

  Numeric scalar above 0 and at most 1. Weight of the lowest acceptable
  utility in the utility benchmark, as in
  [`sim_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md);
  it is the weight `w_u` of Lu et al. (2025), who use 0.6. Defaults to
  0.5.

- utility_prior:

  Numeric vector of two positive numbers. Beta prior of the utility of a
  combination divided by 100. Defaults to `c(1, 1)`.

- n_star:

  Integer scalar. With at least this many patients at the current
  combination and a DLT rate between `lambda_e` and `lambda_d`, the next
  combination is chosen from the current one and the two below it.
  Defaults to 6.

- tie_break:

  Character scalar. Choice among the combinations of equal desirability:
  `"higher"` (the default) keeps those with the highest sum of the two
  levels and draws one of them at random when several remain; `"random"`
  draws one of all the tied combinations. See Details.

- no_candidate:

  Character scalar. What happens when none of the combinations allowed
  for the next cohort is admissible: `"nearest"` (the default) goes to
  the admissible combination nearest to the current one; `"stop"` ends
  the trial without an OBD combination. See Details.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. `doses` has one row per combination, with the
DLT and response rates in which a pending patient counts by the fraction
of the window followed, and the desirability of every combination, the
posterior probability that its mean utility exceeds the benchmark.

## Details

The current combination is that of the last cohort, also when it is not
the one that the design had called for. The decision needs a share
`min_completed_share` of the patients at the current combination who
have finished both assessments; until then the design waits. When
combinations tie and the design chooses at random, the function returns
all of them in `next_dose`. The maximum number of cohorts is not
checked.

## References

Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
utility-based Bayesian optimal interval design for dose optimization in
cancer drug-combination trials. Statistics in Biopharmaceutical
Research, 17(2), 266-276.
[doi:10.1080/19466315.2024.2370403](https://doi.org/10.1080/19466315.2024.2370403)

## See also

[`sim_tite_comb_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
patients <- data.frame(
  dose_a    = c(1, 1, 1, 1, 1, 1),
  dose_b    = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 70, 80, 90),
  tox_time  = c(NA, NA, NA, NA, 85, NA),
  resp_time = c(NA, 30, NA, 95, 100, NA)
)
x <- tite_comb_boin12_next(target = 0.35, target_resp = 0.25,
                           patients = patients, time = 131,
                           n_doses = c(3, 4), window = 30,
                           resp_window = 60)
x
#> TITE-Comb-BOIN12 design: dose for the next cohort
#>   target DLT rate      : 0.35
#>   lowest response rate : 0.25
#>   DLT rate             : low at most 0.276, high at least 0.419
#>   time                 : 131
#> 
#> Decision: stay at A1B2
#>   The DLT rate at A1B2 is 0.333, between lambda_e = 0.276 and lambda_d =
#>   0.419: of A1B1, A1B2, A2B2 and A1B3, the admissible one with the highest
#>   desirability is next.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate Desirability        Status
#>  A1B1        3       0    0     1    0.000      0.333        0.269       treated
#>  A1B2        3       1    1     2    0.333      0.745        0.454 current, next
x$next_dose
#>      dose_a dose_b
#> [1,]      1      2
```
