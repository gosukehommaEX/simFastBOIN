# Next Dose in a PKBOIN-12 Trial

Decide the dose of the next cohort of a trial run with the PKBOIN-12
design of Sun and Tu (2025) from the DLTs, the responses and the PK
values of the patients so far. The rules are those of
[`sim_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
pkboin12_next(
  target,
  target_resp,
  patients,
  n_doses,
  pk_target,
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
  n_eli_pk = 6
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

- patients:

  Data frame with one row per patient and the columns

  `dose`

  :   Dose level of the patient, from 1.

  `cohort`

  :   Number of the cohort, 1, 2, ..., in the order of entry.

  `dlt`

  :   1 for a DLT and 0 otherwise.

  `resp`

  :   1 for a response and 0 otherwise.

  `pk`

  :   PK value of the patient, for example the AUC.

- n_doses:

  Integer scalar. Number of doses of the trial.

- pk_target:

  Numeric scalar. Target of the mean PK value, the lowest mean at which
  the drug is expected to work.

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

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. `doses` holds the DLT and response rates, the
mean PK value, the probability that the true mean is below `pk_target`
(`prob_low`) and the desirability of every dose, the posterior
probability that its mean utility exceeds the benchmark.

## Details

The current dose is the dose of the last cohort, also when it is not the
one that the design had called for. Doses excluded for their low
exposure stay excluded, so the function takes the decisions after the
earlier cohorts again. With `tie_break = "random"` the function returns
all tied doses in `next_dose`. The maximum number of cohorts is not
checked.

## References

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. Pharmaceutical Statistics, 24(1), e2444.
[doi:10.1002/pst.2444](https://doi.org/10.1002/pst.2444)

## See also

[`sim_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
patients <- data.frame(
  dose   = c(1, 1, 1, 2, 2, 2),
  cohort = c(1, 1, 1, 2, 2, 2),
  dlt    = c(0, 0, 0, 0, 1, 0),
  resp   = c(0, 1, 0, 1, 1, 0),
  pk     = c(1500, 2100, 1800, 3900, 4600, 3500)
)
x <- pkboin12_next(target = 0.35, target_resp = 0.25, patients = patients,
                   n_doses = 5, pk_target = 6000)
x
#> PKBOIN-12 design: dose for the next cohort
#>   target DLT rate      : 0.35
#>   lowest response rate : 0.25
#>   DLT rate             : low at most 0.276, high at least 0.419
#>   mean PK value        : adequate above 4800
#> 
#> Decision: stay at dose 2
#>   The DLT rate at dose 2 is 0.333, between lambda_e = 0.276 and lambda_d =
#>   0.419: of doses 1, 2 and 3, the admissible one with the highest
#>   desirability is next.
#> 
#>  Dose Patients DLTs Resp. DLT rate Resp. rate PK mean Pr(low PK) Desirability        Status
#>     1        3    0     1    0.000      0.333    1800      1.000        0.269       treated
#>     2        3    1     2    0.333      0.667    4000      1.000        0.339 current, next
#>     3        0    0     0        -          -       -          -        0.295   not treated
#>     4        0    0     0        -          -       -          -        0.295   not treated
#>     5        0    0     0        -          -       -          -        0.295   not treated
x$next_dose
#> [1] 2
```
