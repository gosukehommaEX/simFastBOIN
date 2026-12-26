# Select the Optimal Biological Dose of PKBOIN-12 Trials

Select the optimal biological dose (OBD) from the final data of one or
more trials of the PKBOIN-12 or TITE-PKBOIN-12 design (Sun and Tu,
2025): the admissible dose with the highest estimated utility between
the lowest dose with a sufficient exposure and the MTD.

## Usage

``` r
pkboin12_select_obd(
  n_pts,
  n_tox,
  n_resp,
  n_tox_resp = NULL,
  pk_mean,
  pk_target,
  target,
  target_resp,
  pk_excluded = NULL,
  pk_min_rule = c("closest", "closest_below"),
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.9,
  psi00 = 40,
  psi11 = 60,
  benchmark_weight = 0.5,
  utility_prior = c(1, 1),
  est_method = c("posterior_mean", "observed", "tail_probability"),
  early_stop = NULL
)
```

## Arguments

- n_pts:

  Integer vector of patients treated at each dose, or a matrix with one
  row per trial.

- n_tox, n_resp:

  DLT and response counts of the same shape as `n_pts`.

- n_tox_resp:

  Counts of the patients with both a DLT and a response, of the same
  shape as `n_pts`, or `NULL`. Needed unless `psi00 + psi11` is 100, in
  which case the utility depends on the margins alone. Defaults to
  `NULL`.

- pk_mean:

  Mean pharmacokinetic (PK) value observed at each dose, of the same
  shape as `n_pts`. The values of the doses without patients are ignored
  and can be `NA`.

- pk_target:

  Numeric scalar. Target of the mean PK value, the lowest mean at which
  the drug is expected to work.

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

- pk_excluded:

  Logical vector or matrix of the same shape as `n_pts`, `TRUE` for the
  doses excluded for their PK values during the trial, or `NULL` (the
  default) for none.

- pk_min_rule:

  Character scalar. Lowest dose of the selection: `"closest"` (the
  default), the dose whose isotonic mean PK value is closest to
  `pk_target`, as Sun and Tu (2025) write; or `"closest_below"`, the
  closest among the doses whose isotonic mean is below `pk_target`, or
  the lowest dose tried when there is none, as in the program of the
  authors.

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

- est_method:

  Character scalar. Estimate of the utility of a dose:
  `"posterior_mean"` (the default), the posterior mean of the
  quasi-binomial model given in Section 4 of the Supplement of Lin et
  al. (2020); `"observed"`, the observed mean utility, which the example
  of Section 6 of that Supplement reports; or `"tail_probability"`, the
  desirability used during the trial, which the 'escalation' package
  uses.

- early_stop:

  Logical vector or `NULL`. `TRUE` for the trials stopped early, which
  select no OBD. Defaults to `NULL`, no early stop.

## Value

A list with the components of
[`boin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_select_obd.md),
in which `obd`, `reason` and `utility` have the same meaning, and

- lowest_dose:

  Integer vector of the lowest dose that could be selected in each
  trial, `NA` for the trials stopped early.

## Details

Only the doses with at least one patient are considered. The DLT rates
are made monotone by isotonic regression with equal weights, and the MTD
is the dose whose estimate is closest to `target`. Among doses with the
same estimate it is the highest one when the estimate is not above
`target` and the lowest one otherwise, as in BOIN, while
[`boin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_select_obd.md)
always takes the highest one. The program of the authors breaks ties in
the same way, but it gives the doses without patients the rate `target`
in the isotonic regression, which can change the MTD, and it always
selects a dose. The mean PK values are made monotone by isotonic
regression with the numbers of patients as weights, and the lowest dose
of the selection follows from `pk_min_rule`, ties to the lower dose.
When it is above the MTD, the MTD becomes the only candidate. The OBD is
the admissible dose between the two, not excluded for its PK values,
with the highest estimate of the utility, ties to the lower dose. When
there is none, no OBD is selected.

The results of Sun and Tu (2025) follow `"closest_below"`. With
`"closest"` a dose just below the target exposure is often passed over
for the next higher one, even when its utility is higher.

## References

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. Pharmaceutical Statistics, 24(2), e2444.
[doi:10.1002/pst.2444](https://doi.org/10.1002/pst.2444)

## See also

[`sim_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md),
[`pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md),
[`boin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_select_obd.md)

## Examples

``` r
pkboin12_select_obd(
  n_pts = c(3, 6, 12, 9, 0, 0), n_tox = c(0, 0, 2, 3, 0, 0),
  n_resp = c(0, 2, 7, 5, 0, 0),
  pk_mean = c(1900, 3800, 5700, 6600, NA, NA), pk_target = 6000,
  target = 0.35, target_resp = 0.25
)
#> $obd
#> [1] 3
#> 
#> $reason
#> [1] "selected"
#> 
#> $utility
#>      DL1  DL2      DL3      DL4 DL5 DL6
#> [1,]  44 57.5 65.71429 58.18182  NA  NA
#> 
#> $lowest_dose
#> [1] 3
#> 
```
