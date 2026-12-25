# Next Dose Combination in a BOIN-ETC Trial

Decide the dose combination of the next cohort of a trial run with the
BOIN-ETC design of Kakizume et al. (2024) from the numbers of patients,
DLTs and responses at every combination: the next combination of the
current subtrial or the first one of the next subtrial. The rules are
those of
[`sim_boin_etc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
boin_etc_next(
  target,
  target_resp,
  n_pts,
  n_tox,
  n_resp,
  current,
  subtrials = c("etc1", "etc2", "etc3"),
  n_earlystop = 6,
  etc1_start = c("diagonal", "below"),
  rule4 = c("paper", "authors_code"),
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL,
  prior = rep(1/6, 6),
  cutoff_eli = 0.95,
  p_eli = NULL
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, phi.

- target_resp:

  Numeric scalar. Target response probability, delta, as in
  [`sim_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md).

- n_pts, n_tox, n_resp:

  Integer matrices with one row per dose level of drug A and one column
  per dose level of drug B. Numbers of patients treated, of patients
  with a DLT and of patients with a response at every combination.

- current:

  Integer vector of length two. Dose levels of drug A and drug B of the
  combination of the last cohort.

- subtrials:

  Character scalar. The division of the dose matrix into subtrials and
  their starting combinations: `"etc1"` (the default), `"etc2"` or
  `"etc3"`, BOIN-ETC1, 2 and 3 of the figures and tables of Kakizume et
  al. (2024). See Details.

- n_earlystop:

  Integer scalar. A subtrial ends when the combination chosen for the
  next cohort has this many patients (n_stop of Kakizume et al., 2024).
  Defaults to 6.

- etc1_start:

  Character scalar. Starting combination of a row subtrial of `"etc1"`:
  `"diagonal"` (the default) one level of drug B below the candidate of
  the previous subtrial, as the text and the figures of Kakizume et
  al. (2024) state; `"below"` the same level of drug B, the rule of the
  code of the authors that produced their published results. See
  Details.

- rule4:

  Character scalar. Choice among the neighboring combinations when the
  DLT rate is between `lambda1` and `lambda2` and the response rate at
  most `eta1`: `"paper"` (the default) the rule of the text;
  `"authors_code"` the rule of the code of the authors, needed to
  reproduce their results for BOIN-ETC1. See Details.

- p_saf, p_tox, p_saf_resp, prior:

  Design parameters of the BOIN-ET boundaries, as in
  [`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md).
  The defaults give `(lambda1, lambda2, eta1) = (0.14, 0.35, 0.48)` for
  a target DLT probability of 0.30 and a target response probability of
  0.60.

- cutoff_eli:

  Numeric scalar. A combination is excluded, with the higher
  combinations of its subtrial, when the posterior probability that its
  DLT rate exceeds `p_eli` is above this cutoff. Defaults to 0.95.

- p_eli:

  Numeric scalar or `NULL`. DLT probability of the exclusion rule.
  Defaults to `NULL`, `target`.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. The decision is `"new subtrial"` when the
current subtrial has ended and another one starts. When combinations
tie, `next_dose` holds all of them. The additional component `candidate`
holds the candidate of the subtrial that has ended, `NULL` when it goes
on or has none.

## Details

Within a subtrial the decision is that of
[`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md).
When it does not settle the dose, the design goes to the next higher
combination of the subtrial if it has not been tried, and otherwise to
the one with the highest response rate among the current combination and
its neighbors in the subtrial, a tie being broken at random. A subtrial
ends when the next combination already has `n_earlystop` patients. The
maximum number of cohorts is not checked.

The function finds the current subtrial from `current`: the first column
and the last row belong to the first subtrial, and every other
combination to one of the later ones, given by `subtrials`.

## References

Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
Bayesian optimal interval design considering efficacy and toxicity to
identify the optimal dose combinations. Statistical Methods in Medical
Research, 33(4), 716-727.
[doi:10.1177/09622802241236936](https://doi.org/10.1177/09622802241236936)

## See also

[`sim_boin_etc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md),
[`boin_etc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_select_obd.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Three levels of drug A and three of drug B; the last cohort was treated
# at A2B1
n_pts  <- rbind(c(3, 0, 0), c(3, 0, 0), 0)
n_tox  <- rbind(c(0, 0, 0), c(1, 0, 0), 0)
n_resp <- rbind(c(0, 0, 0), c(2, 0, 0), 0)
boin_etc_next(target = 0.30, target_resp = 0.60, n_pts = n_pts,
              n_tox = n_tox, n_resp = n_resp, current = c(2, 1))
#> BOIN-ETC design: dose for the next cohort
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   DLT rate             : low at most 0.140, high at least 0.350
#>   response rate        : above 0.480 for a stay
#> 
#> Decision: stay at A2B1
#>   The DLT rate at A2B1 is 0.333, between lambda1 = 0.140 and lambda2 = 0.350,
#>   and the response rate is 0.667, above eta1 = 0.480: the rule calls for a
#>   stay along the current subtrial.
#> 
#>  Dose Patients DLTs Resp. DLT rate Resp. rate        Status
#>  A1B1        3    0     0    0.000      0.000       treated
#>  A2B1        3    1     2    0.333      0.667 current, next

# With six patients there the subtrial ends and the next one starts
n_pts[2, 1] <- 6
n_resp[2, 1] <- 4
x <- boin_etc_next(target = 0.30, target_resp = 0.60, n_pts = n_pts,
                   n_tox = n_tox, n_resp = n_resp, current = c(2, 1))
x
#> BOIN-ETC design: dose for the next cohort
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   DLT rate             : low at most 0.140, high at least 0.350
#>   response rate        : above 0.480 for a stay
#> 
#> Decision: start the next subtrial at A1B2
#>   The DLT rate at A2B1 is 0.167, between lambda1 = 0.140 and lambda2 = 0.350,
#>   and the response rate is 0.667, above eta1 = 0.480: the rule calls for a
#>   stay along the current subtrial.
#>   The current subtrial ends with the candidate A2B1, which has at least
#>   'n_earlystop' = 6 patients.
#> 
#>  Dose Patients DLTs Resp. DLT rate Resp. rate  Status
#>  A1B1        3    0     0    0.000      0.000 treated
#>  A2B1        6    1     4    0.167      0.667 current
#>  A1B2        0    0     0        -          -    next
x$candidate
#> dose_a dose_b 
#>      2      1 
```
