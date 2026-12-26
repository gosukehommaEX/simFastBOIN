# Next Dose Combination in a Waterfall Trial

Decide the dose combination of the next cohort of a trial run with the
waterfall design of Zhang and Yuan (2016) from the numbers of patients
and DLTs at every combination: the next combination of the current
subtrial or the first one of the next subtrial. The rules are those of
[`sim_waterfall`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md),
so the decisions taken during the trial are the ones whose operating
characteristics it reports.

## Usage

``` r
waterfall_next(
  target,
  n_pts,
  n_tox,
  current,
  cohort_size,
  n_cohort = NULL,
  n_earlystop = 12,
  p_saf = NULL,
  p_tox = NULL,
  cutoff_eli = 0.95,
  extrasafe = FALSE,
  offset = 0.05,
  bound_mtd = FALSE
)
```

## Arguments

- target:

  Numeric scalar. Target DLT probability, for example 0.30.

- n_pts, n_tox:

  Integer matrices with one row per dose level of drug A, the drug with
  fewer levels, and one column per dose level of drug B. Numbers of
  patients treated and of patients with a DLT at every combination.

- current:

  Integer vector of length two. Dose levels of drug A and drug B of the
  combination of the last cohort.

- cohort_size:

  Integer scalar. Number of patients per cohort.

- n_cohort:

  Integer vector with one element per dose level of drug A, or `NULL`.
  Maximum number of cohorts of the first, second, ... subtrial. Defaults
  to `NULL`, which gives every subtrial about four patients per dose of
  the subtrial (see Details).

- n_earlystop:

  Integer scalar. A subtrial ends once this many patients have been
  treated at the dose chosen for its next cohort. Defaults to 12.

- p_saf:

  Numeric scalar. Highest DLT probability deemed subtherapeutic.
  Defaults to `0.6 * target`.

- p_tox:

  Numeric scalar. Lowest DLT probability deemed overly toxic. Defaults
  to `1.4 * target`.

- cutoff_eli:

  Numeric scalar. Posterior probability cutoff for eliminating a
  combination. Defaults to 0.95.

- extrasafe:

  Logical scalar. Apply the stricter safety stopping rule at the lowest
  dose of every subtrial. Defaults to `FALSE`.

- offset:

  Numeric scalar between 0 and 0.5. Amount by which `cutoff_eli` is
  relaxed for the safety stopping rule. Defaults to 0.05.

- bound_mtd:

  Logical scalar. Require the estimate at the candidate MTD of a
  subtrial to be below the de-escalation boundary. Defaults to `FALSE`.

## Value

An object of class `dose_next`, as returned by
[`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md),
without a backfill dose. The decision is `"new subtrial"` when the
current subtrial has ended and another one starts. The additional
component `candidate` holds the candidate MTD of the subtrial that has
ended, `NULL` when it goes on or has none.

## Details

Within a subtrial the decision is that of
[`boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md).
A subtrial ends when the next combination already has `n_earlystop`
patients or when its maximum number of cohorts is enrolled. The first
rule is that of the 'BOIN' package; in the article a subtrial ends when
the current combination has that many patients, whatever the decision.
The next subtrial runs along the row below that of the candidate MTD of
the one that has ended, starting one column to the right of the
candidate.

The function finds the current subtrial from `current`: the first column
and the last row belong to the first subtrial, and the rest of every
other row is a subtrial of its own. With the option `titration` of
[`sim_waterfall`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md)
the first subtrial begins with one patient per dose, up to the first
DLT; use the function from the first full cohort on.

## References

Zhang, L. and Yuan, Y. (2016). A Practical Bayesian Design to Identify
the Maximum Tolerated Dose Contour for Drug Combination Trials.
Statistics in Medicine, 35(27), 4924-4936.

## See also

[`sim_waterfall`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md),
[`waterfall_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_select_mtd.md),
[`plot.dose_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.dose_next.md)

## Examples

``` r
# Three levels of drug A and four of drug B. The first subtrial has reached
# A3B2, where three of six patients had a DLT
n_pts <- rbind(c(3, 0, 0, 0), c(3, 0, 0, 0), c(9, 6, 0, 0))
n_tox <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 0), c(2, 3, 0, 0))
waterfall_next(target = 0.30, n_pts = n_pts, n_tox = n_tox,
               current = c(3, 2), cohort_size = 3)
#> Waterfall design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#> 
#> Decision: de-escalate to A3B1
#>   The DLT rate at A3B2 is 0.500, above lambda_d = 0.359: the rule calls for a
#>   de-escalation along the current subtrial.
#> 
#>  Dose Patients DLTs DLT rate  Status
#>  A1B1        3    0    0.000 treated
#>  A2B1        3    0    0.000 treated
#>  A3B1        9    2    0.222    next
#>  A3B2        6    3    0.500 current

# With twelve patients at A3B1 the subtrial ends and the next one starts
n_pts[3, 1] <- 12
n_tox[3, 1] <- 3
x <- waterfall_next(target = 0.30, n_pts = n_pts, n_tox = n_tox,
                    current = c(3, 2), cohort_size = 3)
x
#> Waterfall design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#> 
#> Decision: start the next subtrial at A2B2
#>   The DLT rate at A3B2 is 0.500, above lambda_d = 0.359: the rule calls for a
#>   de-escalation along the current subtrial.
#>   The current subtrial ends with the candidate MTD A3B1.
#> 
#>  Dose Patients DLTs DLT rate  Status
#>  A1B1        3    0    0.000 treated
#>  A2B1        3    0    0.000 treated
#>  A3B1       12    3    0.250 treated
#>  A2B2        0    0        -    next
#>  A3B2        6    3    0.500 current
x$candidate
#> dose_a dose_b 
#>      3      1 
```
