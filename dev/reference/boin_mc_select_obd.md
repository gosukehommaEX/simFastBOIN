# Select the Optimal Dose Combination of BOIN-MC Trials

Select the optimal dose of a drug A, alone or together with a drug B,
from the final data of one or more trials of the BOIN-MC design of
Takeda and Kojima (2026). The DLT rates are made monotone along both
drugs, the maximum tolerated dose combination (MTDC) of every level of
drug B bounds the candidates of that level, and the candidate with the
highest estimated utility is selected.

## Usage

``` r
boin_mc_select_obd(
  n_pts,
  n_tox,
  n_resp,
  target,
  target_resp,
  target_resp_comb = target_resp,
  p_saf_resp = NULL,
  p_saf_resp_comb = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.95,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0,
  early_stop = NULL,
  boinmc_compatible = FALSE
)
```

## Arguments

- n_pts, n_tox, n_resp:

  Numeric matrices for a single trial, with one row per level of drug A
  and one column per level of drug B, the first of which is drug A
  alone, or arrays with dimensions trial by level of drug A by level of
  drug B, of the patients treated, the DLTs and the responses.

- target:

  Numeric scalar. Target DLT probability.

- target_resp:

  Numeric scalar. Lowest response probability of interest of drug A
  alone. A dose is excluded when its response rate is likely below it,
  and the backfill doses start from the lowest dose whose response rate
  reaches the boundary `eta1` derived from it.

- target_resp_comb:

  Numeric scalar. The same as `target_resp` for the combinations.
  Defaults to `target_resp`.

- p_saf_resp:

  Numeric scalar or `NULL`. Response probability deemed subtherapeutic,
  used for the response boundary. Defaults to `0.6 * target_resp`.

- p_saf_resp_comb:

  Numeric scalar or `NULL`. The same as `p_saf_resp` for the
  combinations. Defaults to `0.6 * target_resp_comb`.

- cutoff_eli:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded, together with every higher dose, when the posterior
  probability that its DLT rate exceeds `target` is above this cutoff.
  Defaults to 0.95.

- cutoff_eli_resp:

  Numeric scalar. A dose with `n_elimination` patients or more is
  excluded alone when the posterior probability that its response rate
  is below `target_resp` (`target_resp_comb` for a combination) is above
  this cutoff. Defaults to 0.95, the example of Takeda and Kojima
  (2026).

- psi00, psi11:

  Numeric scalars. Scores of a patient without DLT or response and of a
  patient with both, which define, with `psi_resp_no_dlt` and
  `psi_dlt_no_resp`, the utility used to choose the backfill dose and
  the OBD. Default to 40 and 60.

- psi_resp_no_dlt, psi_dlt_no_resp:

  Numeric scalars. Scores of a patient with a response and no DLT and of
  a patient with a DLT and no response. Default to 100 and 0. The
  'bfboinet' package calls them `ppsi10` and `ppsi01`.

- early_stop:

  Logical vector or `NULL`. Trials that ended without an optimal dose of
  drug A alone, which select nothing. Defaults to `NULL`, no trial.

- boinmc_compatible:

  Logical scalar. Follow the program of Takeda and Kojima, with which
  the tables of the article were made, where it departs from the
  article, see Details. Defaults to `FALSE`.

## Value

A list with components

- obd_a, obd_b:

  Integer vectors, the levels of drug A and of drug B (0 for drug A
  alone) selected in every trial, `NA` when none is.

- mtd_a:

  Integer matrix, trial by level of drug B, the level of drug A of the
  MTDC.

- tox_est:

  Array of the isotonic estimates of the DLT rates.

- utility:

  Array of the estimated utilities of the combinations with patients.

## Details

The DLT rate of every combination, tried or not, is estimated by
`(y + 0.05) / (n + 0.1)` and made non-decreasing in both levels by the
unweighted least-squares fit of bivariate isotonic regression (Dykstra
and Robertson, 1982). Takeda and Kojima (2026) do not mention weights,
and the program of the authors uses none. At every level of drug B the
MTDC is the combination whose estimate is closest to `target`, the one
with the highest level of drug A among tied combinations.

The candidates are the combinations with patients, up to the MTDC of
their level of drug B, whose own data meet the criteria of `cutoff_eli`
and `cutoff_eli_resp`. Their utility is \$\$\psi\_{10} p_E (1 - p_T) +
\psi\_{11} p_E p_T + \psi\_{00} (1 - p_E) (1 - p_T) + \psi\_{01} (1 -
p_E) p_T,\$\$ with the isotonic DLT rate \\p_T\\, the observed response
rate \\p_E\\ and the scores `psi_resp_no_dlt`, `psi11`, `psi00` and
`psi_dlt_no_resp`. Ties go to the lowest sum of the two levels, then to
the lowest level of drug B. The article does not say how ties are
broken, or whether combinations without patients or with unacceptable
data can be selected.

A combination without patients enters the isotonic regression with a
rate of 0.5. When it has a lower level of drug A than the first
combination tried at the same level of drug B, it raises the estimates
of the combinations above it. With `boinmc_compatible = TRUE`, the rules
of the program of the authors, it takes the rate of the first
combination tried instead, see
[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md).

## References

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. Statistical Methods in Medical
Research, 35(12), 2597-2614.
[doi:10.1177/09622802261488216](https://doi.org/10.1177/09622802261488216)

Dykstra, R. L. and Robertson, T. (1982). An algorithm for isotonic
regression for two or more independent variables. The Annals of
Statistics, 10(3), 708-716.
[doi:10.1214/aos/1176345866](https://doi.org/10.1214/aos/1176345866)

## See also

[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md),
[`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md)

## Examples

``` r
# Three levels of drug A, alone (B0) and with two levels of drug B
n_pts <- matrix(c(3, 9, 6,  0, 6, 3,  0, 9, 6), nrow = 3)
n_tox <- matrix(c(0, 1, 2,  0, 1, 1,  0, 2, 3), nrow = 3)
n_resp <- matrix(c(0, 3, 2,  0, 3, 1,  0, 6, 4), nrow = 3)
boin_mc_select_obd(n_pts, n_tox, n_resp, target = 0.30, target_resp = 0.25)
#> $obd_a
#> [1] 2
#> 
#> $obd_b
#> [1] 2
#> 
#> $mtd_a
#>      B0 B1 B2
#> [1,]  3  2  2
#> 
#> $tox_est
#> , , B0
#> 
#>              A1        A2        A3
#> [1,] 0.01612903 0.1153846 0.3360656
#> 
#> , , B1
#> 
#>             A1        A2        A3
#> [1,] 0.3360656 0.3360656 0.3387097
#> 
#> , , B2
#> 
#>             A1        A2  A3
#> [1,] 0.3626374 0.3626374 0.5
#> 
#> 
#> $utility
#> , , B0
#> 
#>            A1       A2       A3
#> [1,] 39.35484 55.38462 46.55738
#> 
#> , , B1
#> 
#>      A1       A2       A3
#> [1,] NA 56.55738 46.45161
#> 
#> , , B2
#> 
#>      A1       A2 A3
#> [1,] NA 65.49451 60
#> 
#> 
```
