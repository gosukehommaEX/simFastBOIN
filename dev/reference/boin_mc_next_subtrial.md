# Next Subtrial of a BOIN-MC Trial

Find the dose combinations of the next subtrial of a trial run with the
BOIN-MC design of Takeda and Kojima (2026), from the data of the
finished subtrials. The rules are those of
[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md),
so that a trial is run with the rules whose operating characteristics
were evaluated. Within a subtrial, doses are escalated and patients
backfilled as in the BF-BOIN-ET design, see
[`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md).

## Usage

``` r
boin_mc_next_subtrial(
  n_pts,
  n_tox,
  n_resp,
  target,
  target_resp,
  target_resp_comb = target_resp,
  comb_start = c("obd", "lowest"),
  n_elimination = 6,
  p_saf = NULL,
  cutoff_eli = 0.95,
  cutoff_eli_resp = 0.95,
  psi00 = 40,
  psi11 = 60,
  psi_resp_no_dlt = 100,
  psi_dlt_no_resp = 0
)
```

## Arguments

- n_pts, n_tox, n_resp:

  Integer matrices with one row per level of drug A and one column per
  level of drug B, the first of which is drug A alone: the patients
  treated so far, the DLTs and the responses, once all patients of the
  finished subtrials have been assessed. Matrices of zeros give the
  first subtrial.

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

- comb_start:

  Character scalar. Level of drug A at which the combination starts:
  `"obd"` (the default) for the OBD of drug A alone, or the level below
  it when the OBD is the MTD, or `"lowest"` for the lowest level.

- n_elimination:

  Integer scalar. Number of patients a dose needs before it can be
  excluded. Defaults to 6.

- p_saf:

  Numeric scalar or `NULL`. Highest DLT probability deemed
  subtherapeutic, used for the escalation boundary. Defaults to
  `0.6 * target`.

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

## Value

An object of class `boin_mc_next_subtrial`, which is a list with
components

- status:

  `"next"` when there is another subtrial, otherwise `"stop"`.

- subtrial:

  Data frame with the levels `dose_a` and `dose_b` (0 for drug A alone)
  of the combinations of the next subtrial in the order of escalation.
  The subtrial starts at the first. No row when there is none.

- step:

  The step of the design the subtrial belongs to: `"1"`, `"2"`, `"3"`
  (higher levels of drug A) or `"3'"` (lower levels), or `NA`.

- stop_reason:

  `NA`, or why no subtrial follows: `"no_monotherapy_obd"`,
  `"combinations_excluded"` or `"completed"`, see
  [`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md).

- mono_mtd, mono_obd:

  The MTD and the OBD of drug A alone, `NA` when not found.

- start:

  The level of drug A at which the combination starts.

- lambda1:

  The boundary of the DLT rate behind the third step.

- n_pts, n_tox, n_resp:

  The data.

## Details

A subtrial counts as finished when its first combination has patients.
The next one is the first of the sequence in
[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md)
whose first combination has none. A subtrial is taken to have excluded
all its combinations when its final data do so with `n_elimination`
patients or more; in a simulated trial this is decided during the
subtrial, when some outcomes may be unknown.

## References

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. Statistical Methods in Medical
Research, 35(12), 2597-2614.
[doi:10.1177/09622802261488216](https://doi.org/10.1177/09622802261488216)

## See also

[`plot.boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.boin_mc_next_subtrial.md),
[`boin_mc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md),
[`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md)

## Examples

``` r
# Drug A alone has been studied at four levels. The MTD is A4 and the OBD is
# A3, so the combination starts at A3
n_pts <- cbind(B0 = c(3, 6, 12, 9), B1 = 0, B2 = 0)
n_tox <- cbind(B0 = c(0, 0, 1, 3), B1 = 0, B2 = 0)
n_resp <- cbind(B0 = c(0, 1, 6, 4), B1 = 0, B2 = 0)
nxt <- boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
                             target_resp = 0.25)
nxt
#> Next subtrial (step 2): from A3B1 to A4B2
#>   combinations         : A3B1 -> A3B2 -> A4B2
#>   drug A alone         : MTD A4, OBD A3
#> 
#> DLTs / responses / patients (B0 is drug A alone)
#>        B0 B1 B2
#> A1  0/0/3  -  -
#> A2  0/1/6  -  -
#> A3 1/6/12  -  -
#> A4  3/4/9  -  -
nxt$subtrial
#>   dose_a dose_b
#> 1      3      1
#> 2      3      2
#> 3      4      2

# After this subtrial, A4 is tried with B1
n_pts[3:4, 2:3] <- c(6, 0, 12, 3)
n_tox[3:4, 2:3] <- c(1, 0, 3, 2)
n_resp[3:4, 2:3] <- c(3, 0, 7, 2)
boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
                      target_resp = 0.25)
#> Next subtrial (step 3): from A4B1
#>   combinations         : A4B1
#>   drug A alone         : MTD A4, OBD A3
#> 
#> DLTs / responses / patients (B0 is drug A alone)
#>        B0    B1     B2
#> A1  0/0/3     -      -
#> A2  0/1/6     -      -
#> A3 1/6/12 1/3/6 3/7/12
#> A4  3/4/9     -  2/2/3
```
