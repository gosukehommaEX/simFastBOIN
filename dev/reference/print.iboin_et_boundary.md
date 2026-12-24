# Print the Decision Boundaries of the iBOIN-ET Design

Print the prior information of an iBOIN-ET design and, for every dose,
the numbers of DLTs and responses behind its decisions.

## Usage

``` r
# S3 method for class 'iboin_et_boundary'
print(x, cohort_size = NULL, ...)
```

## Arguments

- x:

  An object of class `iboin_et_boundary`, from
  [`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md).

- cohort_size:

  Integer scalar or `NULL`. When given, only the numbers of patients
  that are multiples of the cohort size are shown. Defaults to `NULL`,
  every number of patients.

- ...:

  Unused.

## Value

The object `x`, invisibly.

## Details

The table has three rows for every dose. The design de-escalates when
the number of DLTs reaches the second row. Otherwise it stays when the
number of responses exceeds the third row, and with fewer responses it
escalates when the number of DLTs is at most the first row and chooses
among the neighboring doses when it is above. A de-escalation boundary
printed as `NA` means that no number of DLTs leads to de-escalation.

## See also

[`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md),
[`plot.iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/plot.iboin_et_boundary.md)

## Examples

``` r
bd <- iboin_et_boundary(
  target = 0.30, target_resp = 0.50,
  skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
  skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
  prior_ess = 5, max_n = 30, method = "marginal"
)
print(bd, cohort_size = 3)
#> M-iBOIN-ET decision boundaries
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
#> DL1 escalate if # of DLT <=    0 1 1  1  2  2  2  3  3  4
#> DL1 de-escalate if # of DLT >= 3 4 5  6  7  8  9 10 11 12
#> DL1 stay if # of responses >   1 3 4  5  6  7  9 10 11 12
#> DL2 escalate if # of DLT <=    0 0 1  1  1  2  2  2  3  3
#> DL2 de-escalate if # of DLT >= 2 3 4  5  6  7  9 10 11 12
#> DL2 stay if # of responses >   1 2 3  5  6  7  8  9 11 12
#> DL3 escalate if # of DLT <=    0 0 0  1  1  1  2  2  3  3
#> DL3 de-escalate if # of DLT >= 2 3 4  5  6  7  8  9 10 11
#> DL3 stay if # of responses >   0 1 3  4  5  6  7  9 10 11
#> DL4 escalate if # of DLT <=    0 0 0  0  1  1  1  2  2  3
#> DL4 de-escalate if # of DLT >= 1 2 3  4  5  6  7  8 10 11
#> DL4 stay if # of responses >   0 1 2  3  5  6  7  8  9 11
#> DL5 escalate if # of DLT <=    0 0 0  0  1  1  1  2  2  2
#> DL5 de-escalate if # of DLT >= 1 2 3  4  5  6  7  8  9 10
#> DL5 stay if # of responses >   0 0 2  3  4  5  6  8  9 10
```
