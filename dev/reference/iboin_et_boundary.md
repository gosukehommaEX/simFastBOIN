# Decision Boundaries of the iBOIN-ET Design

Tabulate the boundaries of the iBOIN-ET design of Zhao, Liu and Takeda
(2023), which brings prior information on the DLT and response
probabilities of every dose into the BOIN-ET design. The prior
information is a pair of skeletons, the prior DLT probability and the
prior response probability of each dose, and a prior effective sample
size (PESS), the number of patients the prior is worth. The boundaries
depend on the dose and on the number of patients treated there.

## Usage

``` r
iboin_et_boundary(
  target,
  target_resp,
  skeleton,
  skeleton_resp,
  prior_ess,
  max_n,
  method = c("joint", "marginal"),
  robust = FALSE,
  p_saf = NULL,
  p_tox = NULL,
  p_saf_resp = NULL
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.30.

- target_resp:

  Numeric scalar. Target response probability, for example 0.50.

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

- max_n:

  Integer scalar. Largest number of patients that can be treated at a
  single dose, which is the number of columns of the resulting tables.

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

- p_saf:

  Numeric scalar or `NULL`. Highest DLT probability deemed
  subtherapeutic. Defaults to `0.1 * target`.

- p_tox:

  Numeric scalar or `NULL`. Lowest DLT probability deemed overly toxic.
  Defaults to `1.4 * target`.

- p_saf_resp:

  Numeric scalar or `NULL`. Highest response probability deemed
  subtherapeutic. Defaults to `0.6 * target_resp`.

## Value

An object of class `iboin_et_boundary`, which is a list with components

- prior:

  Array of the prior probabilities of the six hypotheses: DLT
  probability equal to `p_saf`, `target` or `p_tox`, by response
  probability equal to `p_saf_resp` or `target_resp`, by dose.

- n:

  Number of patients, 1 to `max_n`.

- b_esc:

  Integer matrix, doses by numbers of patients. The number of DLTs up to
  which the observed DLT rate counts as at most `lambda1`.

- b_deesc:

  Integer matrix. De-escalate when the number of DLTs reaches this
  value; a value above the number of patients means that no number of
  DLTs de-escalates.

- b_resp:

  Integer matrix. The number of responses up to which the observed
  response rate counts as at most `eta1`.

- lambda1, lambda2, eta1:

  Numeric matrices of the boundaries of the rates; see the details for
  those of the J-iBOIN-ET design.

- searched:

  Logical matrix marking the toxicity boundaries of the M-iBOIN-ET
  design found by search rather than by the closed form.

- prior_ess:

  The prior effective sample sizes used, after the robust prior has been
  applied.

- prior_obd:

  The prior OBD: the dose with the highest prior response probability
  among those up to the prior MTD, the dose whose prior DLT probability
  is closest to `target`.

- base:

  The
  [`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md)
  object of the design without prior information.

together with the design parameters used.

## Details

At a dose with `n` patients, `y` DLTs and `x` responses the design
de-escalates when `y >= b_deesc`. Otherwise it stays when `x > b_resp`,
escalates when `y <= b_esc` and `x <= b_resp`, and in the remaining case
chooses among the dose and its neighbors as the BOIN-ET design does; see
[`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md).

The BOIN-ET design chooses its boundaries to minimize the probability of
an incorrect decision under six point hypotheses with equal prior
probabilities. The iBOIN-ET design derives the prior probabilities at
each dose from the skeletons and the PESS: the posterior probabilities
of the hypotheses given `x` DLTs and `y` responses among `prior_ess`
patients, averaged over the binomial distributions with the skeleton
values as probabilities.

For the J-iBOIN-ET design the boundaries are integers: every value of
`lambda1`, `lambda2` and `eta1` inside the open intervals (1) to (3) of
the article gives the same decisions, and the intervals that minimize
the joint probability of an incorrect decision are found by going
through all of them, with `lambda1` between `p_saf` and `target`,
`lambda2` between `target` and `p_tox`, and `eta1` between `p_saf_resp`
and `target_resp`. `lambda1`, `lambda2` and `eta1` hold the end of the
interval that the article recommends for the position of the dose
relative to the prior OBD. The end does not itself belong to the
interval, so compare the counts with `b_esc`, `b_deesc` and `b_resp`,
not the rates with these values. The probability of an incorrect
decision is the formula of Appendix A.1, which takes
`Bin(n * lambda2 - 1)` for the probability of a DLT rate below
`lambda2`, as for the BOIN-ET design. When `n * lambda2` is not a whole
number this is slightly less than the probability of the decision rule
itself; the formula is kept, because Table 2 of the article follows it.

For the M-iBOIN-ET design the boundaries are the closed forms of the
article. They are not restricted to the ranges above, and where they are
negative an observed rate of zero still counts as at most the boundary;
Table 2 (C2) of the article shows an escalation without DLT and response
where `lambda1` is -0.004. For the same reason a dose is never
de-escalated without a DLT. Where the closed form gives
`lambda1 > lambda2`, the pair of integer boundaries with the smallest
probability of an incorrect decision for toxicity is used, as in
[`iboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md).

A dose with a PESS of 0 uses the boundaries of
[`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md)
under both methods, because the article states that iBOIN-ET is
identical to BOIN-ET when the PESS is 0. The article recommends a PESS
between one half of and the whole number of patients per dose, for
example 3 to 6 for 30 patients and 5 doses.

## References

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
information to improve dose optimization design with toxicity and
efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
[doi:10.1002/pst.2281](https://doi.org/10.1002/pst.2281)

Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian optimal
interval design for dose finding based on both efficacy and toxicity
outcomes. Pharmaceutical Statistics, 17(4), 383-395.
[doi:10.1002/pst.1864](https://doi.org/10.1002/pst.1864)

## See also

[`print.iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/print.iboin_et_boundary.md),
[`plot.iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.iboin_et_boundary.md),
[`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md),
[`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md),
[`iboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md)

## Examples

``` r
# Scenario 1 of Zhao, Liu and Takeda (2023)
bd <- iboin_et_boundary(
  target = 0.30, target_resp = 0.50,
  skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
  skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
  prior_ess = 5, max_n = 30
)
print(bd, cohort_size = 3)
#> J-iBOIN-ET decision boundaries
#>   target DLT rate      : 0.3
#>   target response rate : 0.5
#>   p_saf / p_tox        : 0.03 / 0.42
#>   p_saf_resp           : 0.3
#>   prior OBD            : DL3
#>   robust prior         : no
#> 
#> Prior information:
#>     Skeleton (DLT) Skeleton (response) Prior ESS Pr(p_saf) Pr(target) Pr(p_tox)
#> DL1           0.06                0.22         5     0.620      0.243     0.137
#> DL2           0.18                0.33         5     0.368      0.356     0.277
#> DL3           0.30                0.50         5     0.202      0.401     0.398
#> DL4           0.47                0.61         5     0.071      0.387     0.542
#> DL5           0.52                0.72         5     0.049      0.372     0.579
#>     Pr(target_resp)
#> DL1           0.338
#> DL2           0.437
#> DL3           0.590
#> DL4           0.683
#> DL5           0.768
#> 
#> Number of patients treated at the current dose (columns):
#>                                3 6 9 12 15 18 21 24 27 30
#> DL1 escalate if # of DLT <=    0 1 1  2  2  3  3  4  4  5
#> DL1 de-escalate if # of DLT >= 2 3 4  5  6  7  8  9 10 12
#> DL1 stay if # of responses >   1 2 4  5  6  7  8 10 11 12
#> DL2 escalate if # of DLT <=    0 0 1  1  2  2  3  3  4  4
#> DL2 de-escalate if # of DLT >= 2 3 4  5  6  7  8  9 10 11
#> DL2 stay if # of responses >   1 2 3  4  5  7  8  9 10 11
#> DL3 escalate if # of DLT <=    0 0 1  1  2  2  3  3  3  4
#> DL3 de-escalate if # of DLT >= 2 3 4  5  6  7  8  9 10 11
#> DL3 stay if # of responses >   0 1 2  3  5  6  7  8  9 10
#> DL4 escalate if # of DLT <=    0 0 0  1  1  2  2  3  3  3
#> DL4 de-escalate if # of DLT >= 2 2 3  4  6  7  8  9 10 11
#> DL4 stay if # of responses >   0 1 2  3  4  5  6  7  8 10
#> DL5 escalate if # of DLT <=    0 0 0  0  1  1  2  2  3  3
#> DL5 de-escalate if # of DLT >= 2 2 3  4  6  7  8  9 10 11
#> DL5 stay if # of responses >   0 1 2  3  4  5  6  7  8  9

# The boundaries with 6 patients behind Table 2 of the article
bd$b_deesc[, "6"]
#> DL1 DL2 DL3 DL4 DL5 
#>   3   3   3   2   2 
iboin_et_boundary(
  target = 0.30, target_resp = 0.50,
  skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
  skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
  prior_ess = 5, max_n = 6, method = "marginal"
)$b_deesc[, "6"]
#> DL1 DL2 DL3 DL4 DL5 
#>   4   3   3   2   2 
```
