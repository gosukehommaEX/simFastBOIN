# Assign the Next Patient of the Second Stage of a BARD Trial

Compute the probabilities with which the next patient of the second
stage of the BARD design of Zhao et al. (2025) is assigned to each dose.
The assignment is by minimization given the patients treated so far,
those of the first stage included, so that the prognostic factors become
balanced between the doses.

## Usage

``` r
bard_randomize(counts, patient, prob_min = 0.95)
```

## Arguments

- counts:

  A list with one matrix per prognostic factor. Each matrix has one row
  per dose and one column per level of the factor, and holds the numbers
  of patients treated so far, in both stages. Its column names, if any,
  name the levels.

- patient:

  The levels of the new patient, one per factor in the order of
  `counts`: a character vector of column names or an integer vector of
  column numbers.

- prob_min:

  Numeric scalar. Probability \\r\\ that the patient is assigned to the
  dose that leaves the smallest imbalance. Between \\1 / D\\ and 1,
  where \\D\\ is the number of doses. The article recommends 0.85 to
  0.95. Defaults to 0.95.

## Value

A data frame with one row per dose and columns

- dose:

  Row name of the dose in `counts`, or its number.

- n:

  Number of patients treated at the dose so far.

- imbalance:

  Imbalance index \\\omega\\ if the new patient is assigned to the dose.

- probability:

  Probability of assigning the patient to the dose.

## Details

Only the patients who share a level with the new patient matter. For
every factor, take the numbers of patients with the level of the new
patient at each dose, once the new patient has been added to one of the
doses. The imbalance index is the sum over the factors of the difference
between these numbers, equation (1) of the article. With more than two
doses the difference is the range, the largest number minus the
smallest, as proposed by Pocock and Simon (1975).

The dose with the smallest index has the probability `prob_min`, and the
other doses share the rest equally. Doses that are tied for the smallest
index share `prob_min`. When every dose is tied, each has the same
probability. The article does not discuss ties.

The function returns probabilities and draws no random number. To assign
the patient, draw from them, for example with
`sample(res$dose, 1, prob = res$probability)`.

## References

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless
Two-Stage Dose Optimization Design Integrating Backfill and Adaptive
Randomization. Clinical Trials, 22(4), 393-404.
[doi:10.1177/17407745251350596](https://doi.org/10.1177/17407745251350596)

Pocock, S. J. and Simon, R. (1975). Sequential Treatment Assignment with
Balancing for Prognostic Factors in the Controlled Clinical Trial.
Biometrics, 31(1), 103-115.

## See also

[`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md),
[`bard_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md)

## Examples

``` r
# Two factors: 10 patients at the lower dose and 12 at the higher one
counts <- list(
  ecog = matrix(c(4, 8, 6, 4), nrow = 2,
                dimnames = list(c("DL2", "DL3"), c("0", "1"))),
  liver = matrix(c(7, 6, 3, 6), nrow = 2,
                 dimnames = list(c("DL2", "DL3"), c("no", "yes")))
)
bard_randomize(counts, patient = c("0", "yes"))
#>   dose  n imbalance probability
#> 1  DL2 10         5        0.95
#> 2  DL3 12         9        0.05
```
