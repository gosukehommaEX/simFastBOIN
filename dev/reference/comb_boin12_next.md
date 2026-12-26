# Next Dose Combination in a Comb-BOIN12 Trial

Decide the dose combination of the next cohort of a trial run with the
Comb-BOIN12 design of Lu et al. (2025) from the numbers of patients,
DLTs and responses at every combination. The rules are those of
[`sim_comb_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
comb_boin12_next(
  target,
  target_resp,
  n_pts,
  n_tox,
  n_resp,
  current,
  n_tox_resp = NULL,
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

- n_pts, n_tox, n_resp:

  Integer matrices with one row per dose level of drug A and one column
  per dose level of drug B. Numbers of patients treated, of patients
  with a DLT and of patients with a response at every combination.

- current:

  Integer vector of length two. Dose levels of drug A and drug B of the
  combination of the last cohort.

- n_tox_resp:

  Integer matrix of the same shape or `NULL`. Number of patients with
  both a DLT and a response. Can be left out when `psi00 + psi11` is
  100, because the utility does not depend on it then.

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
DLT and response rates and the desirability of every combination, the
posterior probability that its mean utility exceeds the benchmark.

## Details

The desirabilities are those of
[`boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md).
When combinations tie and the design chooses at random, the function
returns all of them in `next_dose`. The maximum number of cohorts is not
checked.

When neither the current combination nor one allowed for the next cohort
is admissible, `no_candidate = "nearest"` gives the nearest admissible
combination, which need not be a lower one even though the DLT rate
calls for a de-escalation; a remark then says so, and
`no_candidate = "stop"` ends the trial instead.

## References

Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
utility-based Bayesian optimal interval design for dose optimization in
cancer drug-combination trials. Statistics in Biopharmaceutical
Research, 17(2), 266-276.
[doi:10.1080/19466315.2024.2370403](https://doi.org/10.1080/19466315.2024.2370403)

## See also

[`sim_comb_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Three levels of drug A and four of drug B; the last cohort was treated at
# A2B1
n_pts  <- rbind(c(3, 0, 0, 0), c(3, 0, 0, 0), 0)
n_tox  <- rbind(c(0, 0, 0, 0), c(1, 0, 0, 0), 0)
n_resp <- rbind(c(1, 0, 0, 0), c(2, 0, 0, 0), 0)
x <- comb_boin12_next(target = 0.35, target_resp = 0.25, n_pts = n_pts,
                      n_tox = n_tox, n_resp = n_resp, current = c(2, 1))
x
#> Comb-BOIN12 design: dose for the next cohort
#>   target DLT rate      : 0.35
#>   lowest response rate : 0.25
#>   DLT rate             : low at most 0.276, high at least 0.419
#> 
#> Decision: stay at A2B1
#>   The DLT rate at A2B1 is 0.333, between lambda_e = 0.276 and lambda_d =
#>   0.419: of A1B1, A2B1, A3B1 and A2B2, the admissible one with the highest
#>   desirability is next.
#> 
#>  Dose Patients DLTs Resp. DLT rate Resp. rate Desirability        Status
#>  A1B1        3    0     1    0.000      0.333        0.269       treated
#>  A2B1        3    1     2    0.333      0.667        0.339 current, next
x$next_dose
#>      dose_a dose_b
#> [1,]      2      1
```
