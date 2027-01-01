# How the package is checked

## Four kinds of checks

Every design of the package is checked in four ways.

- **Tests.** The test suite in `tests/testthat/` checks every function
  on cases whose results are known: decision tables printed in the
  articles, limiting cases in which a design reduces to a simpler one
  with the same random numbers, and values computed beforehand by a
  separate implementation.
- **Separate implementations.** The trials of every simulation engine
  were compared, trial by trial, with an implementation of the same
  rules written in Python and fed with the random numbers of R, whose
  default generator was written again in Python for that purpose. These
  implementations are development files and are not part of the package.
- **Reference implementations.** The scripts in `inst/validation/`
  compare the package with other R packages and with the code of the
  authors of a design, exactly where the rules and the random numbers
  are the same and within simulation error otherwise.
- **Published results.** The scripts in `inst/reproduce/` compare the
  package with the tables and figures of the articles that introduced
  the designs.

This article summarizes the last two. The scripts write their judgments
to the `results/` folders of `inst/reproduce/` and `inst/validation/`,
and every number below is read from those files.

## Judgments

Every compared value receives one of four judgments.

- **PASS.** The value agrees: exactly, or to the printed digits, for a
  value that involves no random numbers, and within the tolerance stated
  in the script for a simulated value. Where the package and the
  reference draw the same trials, the values must be equal; otherwise
  the tolerance is a number of standard errors of the difference between
  two independent simulations, three or four as the script states, plus
  the rounding of the printed value.
- **EXPLAINED.** The value lies outside the tolerance for a reason that
  was found, such as a misprint in the article, or a rule of the program
  of the authors that the article does not describe. The reason is
  registered in `inst/validation/explained.csv`, which has 469 rows.
  Some reasons rest on transcriptions of the programs of the authors
  into Python or C++, which, like the separate implementations, are
  development files and are not part of the package.
- **FAIL.** The value lies outside the tolerance and no reason was
  found. These values are kept and listed below.
- **INFO.** The value is listed for information and not judged: for
  example the results of the default rules of the package where an
  article used other rules, or a quantity that an article does not
  describe well enough to be compared.

A script is run from the root of the source package after
`devtools::load_all()`. It defines its functions, and the function named
in the usage at the top of the script runs the comparison and writes the
results file, for example

``` r

devtools::load_all()
source("inst/reproduce/reproduce_Zhou2021.R")
res <- run_reproduce_zhou2021()
table(res$design, res$judgement)
```

Some scripts take a long time, up to a few hours, and those that compare
with other packages need these packages.

## Summary

| Design | Script | Compared with | PASS | EXPLAINED | FAIL | INFO |
|:---|:---|:---|---:|---:|---:|---:|
| BOIN | reproduce_Liu2015.R | Liu and Yuan (2015) | 16 | 0 | 2 | 0 |
| iBOIN | reproduce_Zhou2021.R | Zhou et al. (2021) | 244 | 6 | 0 | 100 |
| gBOIN | reproduce_Mu2019.R | Mu et al. (2019) | 115 | 3 | 16 | 120 |
| gBOIN | compare-with-UnifiedDoseFinding.R | ‘UnifiedDoseFinding’ | 130 | 0 | 0 | 130 |
| PoP | reproduce_Fu2025.R | Fu, Zhou and Lee (2025) | 546 | 0 | 0 | 0 |
| PoP | compare-with-PoPdesign.R | ‘PoPdesign’ | 152 | 0 | 0 | 0 |
| Accelerated BOIN | reproduce_Kojima2024.R | Kojima et al. (2024) | 165 | 0 | 3 | 168 |
| BARD | reproduce_Zhao2025.R | Zhao et al. (2025) | 458 | 6 | 0 | 42 |
| BOIN-CS, BOIN-CE | reproduce_Chen2026.R | Chen et al. (2026) | 327 | 5 | 0 | 4 |
| Waterfall | reproduce_Zhang2016.R | Zhang and Yuan (2016) | 398 | 0 | 0 | 426 |
| Waterfall | compare-waterfall-with-BOIN.R | ‘BOIN’ | 870 | 0 | 0 | 870 |
| BOIN-ET | reproduce_Takeda2018.R | Takeda et al. (2018) | 220 | 0 | 4 | 13 |
| TITE-BOIN-ET | reproduce_Takeda2020.R | Takeda et al. (2020) | 312 | 0 | 12 | 27 |
| BOIN-ET, TITE-BOIN-ET | compare-with-boinet.R | ‘boinet’ | 508 | 0 | 0 | 0 |
| BF-BOIN-ET | reproduce_Takeda2025.R | Takeda et al. (2025) | 345 | 0 | 99 | 0 |
| BF-BOIN-ET | compare-with-bfboinet.R | ‘bfboinet’ | 85 | 0 | 0 | 0 |
| MAB-BOIN | reproduce_Kojima2026.R | Kojima and Takeda (2026) | 720 | 0 | 0 | 720 |
| BOIN-ETC | reproduce_Kakizume2024.R | Kakizume et al. (2024) | 1168 | 8 | 0 | 996 |
| BOIN-ETC | compare-with-BOINETC.R | Code of Kakizume et al. (2024) | 1801 | 35 | 0 | 144 |
| BOIN-MC | reproduce_TakedaKojima2026.R | Takeda and Kojima (2026) | 1077 | 11 | 0 | 96 |
| gBOIN-ET | reproduce_Takeda2022.R | Takeda et al. (2022) | 131 | 4 | 7 | 260 |
| gBOIN-ET | compare-with-gboinet.R | ‘boinet’ | 156 | 0 | 0 | 156 |
| TITE-gBOIN-ET | reproduce_Takeda2023.R | Takeda et al. (2023) | 846 | 297 | 0 | 190 |
| TITE-gBOIN-ET | compare-with-tite-gboinet.R | ‘boinet’ | 168 | 0 | 0 | 168 |
| iBOIN-ET | reproduce_Zhao2023.R | Zhao, Liu and Takeda (2023) | 738 | 22 | 0 | 550 |
| Two-stage BF-BOIN-ET | reproduce_Takeda2026.R | Takeda et al. (2026) | 3227 | 1 | 0 | 736 |
| BOIN12 | reproduce_Lin2020.R | Lin et al. (2020) | 242 | 1 | 0 | 66 |
| BOIN12 | compare-with-escalation.R | ‘escalation’ | 93 | 6 | 0 | 0 |
| TITE-BOIN12 | reproduce_Zhou2022.R | Zhou et al. (2022) | 121 | 4 | 1 | 162 |
| Comb-BOIN12, TITE-Comb-BOIN12 | reproduce_Lu2025.R | Lu et al. (2025) | 1508 | 0 | 56 | 190 |
| PKBOIN-12, TITE-PKBOIN-12 | reproduce_Sun2025.R | Sun and Tu (2025) | 857 | 24 | 0 | 420 |
| U-BOIN | reproduce_Zhou2019.R | Zhou, Lee and Yuan (2019) | 1340 | 36 | 0 | 0 |
| Paired simulation | reproduce_Sweeting2025.R | Sweeting et al. (2025) | 20 | 0 | 0 | 45 |

Of the 19,773 values judged by the 33 scripts, 19,104 pass, 469 are
explained and 200 fail, and 6,799 more are listed for information. The
sections below describe what each script compares.

## Designs that select the MTD

**BOIN over random scenarios.** `reproduce_Liu2015.R` compares the BOIN
design with the rows “Local BOIN” of Table 3 of Liu and Yuan (2015),
averages over 10,000 random scenarios with three sizes of the steps
around the MTD, within four standard errors plus 0.05. The scenarios
come from
[`random_tox_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
with `method = "probit"`. The article says that the means of its normal
variates were chosen to give these sizes, but not which values they
have; the two values that fail belong to the largest size and change by
as much with the choice of these means. Of the choices tried, none
reproduces all six values of this size.

| Part                             | PASS | EXPLAINED | FAIL | INFO |
|:---------------------------------|-----:|----------:|-----:|-----:|
| Table 3, average difference 0.10 |    6 |         0 |    0 |    0 |
| Table 3, average difference 0.07 |    6 |         0 |    0 |    0 |
| Table 3, average difference 0.15 |    4 |         0 |    2 |    0 |

The agreement of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
with the ‘BOIN’ package is described below.

**iBOIN.** `reproduce_Zhou2021.R` compares
[`iboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md)
with the boundaries of Table 1 of Zhou et al. (2021), exactly, and the
simulations with the rows BOIN, iBOIN and iBOINR (the robust prior) of
Table S.1 of its supporting information, five operating characteristics
in ten scenarios, within four standard errors plus 0.05. The article
does not say whether its simulations select the MTD with or without the
prior information; they are judged with it, and the selection from the
data alone is INFO.

| Part                                        | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------------------------|-----:|----------:|-----:|-----:|
| Table 1                                     |  100 |         0 |    0 |    0 |
| Table S.1, BOIN                             |   48 |         2 |    0 |    0 |
| Table S.1, iBOIN                            |   48 |         2 |    0 |    0 |
| Table S.1, iBOINR                           |   48 |         2 |    0 |    0 |
| Table S.1, iBOIN (MTD from the data alone)  |    0 |         0 |    0 |   50 |
| Table S.1, iBOINR (MTD from the data alone) |    0 |         0 |    0 |   50 |

**gBOIN.** `reproduce_Mu2019.R` compares the boundaries of Table 2 of Mu
et al. (2019) and the selection percentages and numbers of patients of
Table 5 under the elimination rule of the article
(`elim_rule = "posterior"`), within four standard errors plus the
rounding; the rule of the ‘UnifiedDoseFinding’ package
(`elim_rule = "count"`) is INFO. `compare-with-UnifiedDoseFinding.R`
compares the same scenarios with that package, judging the rows with its
elimination rule.

| Part                                  | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------------------|-----:|----------:|-----:|-----:|
| Table 2                               |   14 |         0 |    0 |    0 |
| Table 5, gBOIN                        |  101 |         3 |   16 |    0 |
| Table 5, gBOIN (elimination by count) |    0 |         0 |    0 |  120 |

| Part                  | PASS | EXPLAINED | FAIL | INFO |
|:----------------------|-----:|----------:|-----:|-----:|
| elim_rule = count     |  130 |         0 |    0 |    0 |
| elim_rule = posterior |    0 |         0 |    0 |  130 |

**PoP.** `reproduce_Fu2025.R` compares the decision boundaries of Table
1 of Fu, Zhou and Lee (2025), exactly, and the simulations of PoP and
BOIN with Tables 2, 3, A1 and A2, within four standard errors plus 0.05.
Tables 2 and A2 are averages over random scenarios, generated here by
[`random_tox_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md),
and the standard error there comes from the differences between the
scenarios. Two details of the published simulations are in the program
of the authors only: the rule that eliminates doses from the selection
of the MTD applies to any number of patients (`n_elimination = 1`), and
every random scenario has a dose with a DLT rate within 0.05 of the
target. Table A2 prints the loss 0.15 of the text as 0.2. The Keyboard
design and the CRM of the article are not in the package.
`compare-with-PoPdesign.R` compares the package with ‘PoPdesign’: the
boundaries for 12 targets and four pairs of cutoffs, where a row has the
number of equal values, and the operating characteristics of the
scenarios of Table 3 for cohorts of three patients.

| Part           | PASS | EXPLAINED | FAIL | INFO |
|:---------------|-----:|----------:|-----:|-----:|
| Table 1, PoP   |   40 |         0 |    0 |    0 |
| Table 3, PoP   |   56 |         0 |    0 |    0 |
| Table 3, BOIN  |   56 |         0 |    0 |    0 |
| Table A1, PoP  |   56 |         0 |    0 |    0 |
| Table A1, BOIN |   56 |         0 |    0 |    0 |
| Table 2, PoP   |   60 |         0 |    0 |    0 |
| Table 2, BOIN  |   60 |         0 |    0 |    0 |
| Table A2, BOIN |   18 |         0 |    0 |    0 |
| Table A2, PoP  |  144 |         0 |    0 |    0 |

| Part                     | PASS | EXPLAINED | FAIL | INFO |
|:-------------------------|-----:|----------:|-----:|-----:|
| Boundaries               |   48 |         0 |    0 |    0 |
| Trials without titration |   52 |         0 |    0 |    0 |
| Trials with titration    |   52 |         0 |    0 |    0 |

**Accelerated BOIN.** `reproduce_Kojima2024.R` compares the accelerated
BOIN design (`ABOIN` in the table, `titration_doses = 2` and
`n_earlystop = 6`) and the BOIN design with Tables 1 and 2 of Kojima et
al. (2024), within four standard errors plus the rounding. The BOIN rows
of the article agree with no early stop (`n_earlystop = 100`), although
the text states 12 patients; the rows with 12 patients and the 3+3 rows,
computed in closed form by
[`oc_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md),
are INFO.

| Part                                 | PASS | EXPLAINED | FAIL | INFO |
|:-------------------------------------|-----:|----------:|-----:|-----:|
| Target 0.30, ABOIN                   |   42 |         0 |    0 |    0 |
| Target 0.30, BOIN                    |   42 |         0 |    0 |    0 |
| Target 0.30, BOIN (n_earlystop = 12) |    0 |         0 |    0 |   42 |
| Target 0.30, 3+3                     |    0 |         0 |    0 |   42 |
| Target 0.25, ABOIN                   |   41 |         0 |    1 |    0 |
| Target 0.25, BOIN                    |   40 |         0 |    2 |    0 |
| Target 0.25, BOIN (n_earlystop = 12) |    0 |         0 |    0 |   42 |
| Target 0.25, 3+3                     |    0 |         0 |    0 |   42 |

**BOIN, TITE-BOIN, BF-BOIN and BE-BOIN.** `compare-with-BOIN.R` compares
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
with [`BOIN::get.oc()`](https://rdrr.io/pkg/BOIN/man/get.oc.html) over a
grid of configurations, by equality, since the two draw the same trials
for the same seed, and `compare-with-Zhao2024.R` compares BF-BOIN with
Table 4 of Zhao et al. (2024). These scripts print their results and do
not keep a results file in the package; the tests check the agreement
with the ‘BOIN’ package on smaller settings. The decision tables of
TITE-BOIN are reproduced by the tests entry by entry.

**BARD.** `reproduce_Zhao2025.R` compares the true utilities and the
intercepts of the logistic model of Tables 3, S1, S6 and S7 of Zhao,
Liu, Lin and Yuan (2025), within their rounding, and the simulations of
Tables 4, S2, S3 and S8 for BARD with BF-BOIN in the first stage, for
BOIN-SR and for the full Pocock-Simon randomization, within four
standard errors plus half a unit of the printed digit. The article
compares the difference between the response rates with the margin of
0.05 in double precision, where the package uses a tolerance; the INFO
rows repeat this selection without the tolerance, and one scenario of
Table S8 with the response rate that its values belong to. The versions
of the article with a Bayesian logistic regression model are not part of
the package.

| Part | PASS | EXPLAINED | FAIL | INFO |
|:---|---:|---:|---:|---:|
| Table 3 | 40 | 0 | 0 | 0 |
| Table S1 | 40 | 0 | 0 | 0 |
| Table 4, BARD-BOIN | 64 | 0 | 0 | 0 |
| Table 4, BARD-BOIN (margin without tolerance) | 0 | 0 | 0 | 8 |
| Table 4, BOIN-SR | 63 | 1 | 0 | 0 |
| Table 4, BOIN-SR (margin without tolerance) | 0 | 0 | 0 | 8 |
| Table 4, Pocock-Simon | 32 | 0 | 0 | 0 |
| Table S2, BARD-BOIN | 32 | 0 | 0 | 0 |
| Table S2, BOIN-SR | 32 | 0 | 0 | 0 |
| Table S3, BARD-BOIN | 40 | 0 | 0 | 0 |
| Table S3, BOIN-SR | 16 | 0 | 0 | 0 |
| Table S6 | 11 | 1 | 0 | 0 |
| Table S7 | 12 | 0 | 0 | 0 |
| Table S8, BARD-BOIN | 30 | 2 | 0 | 0 |
| Table S8, BARD-BOIN (margin without tolerance) | 0 | 0 | 0 | 4 |
| Table S8, BOIN-SR | 30 | 2 | 0 | 0 |
| Table S8, BOIN-SR (margin without tolerance) | 0 | 0 | 0 | 4 |
| Table S8, Pocock-Simon | 16 | 0 | 0 | 0 |
| Table S8, BARD-BOIN, response rate 0.152 at DL1 | 0 | 0 | 0 | 8 |
| Table S8, BARD-BOIN, response rate 0.152 at DL1 (margin without tolerance) | 0 | 0 | 0 | 1 |
| Table S8, BOIN-SR, response rate 0.152 at DL1 | 0 | 0 | 0 | 8 |
| Table S8, BOIN-SR, response rate 0.152 at DL1 (margin without tolerance) | 0 | 0 | 0 | 1 |

## Drug combinations

**BOIN drug-combination design.** `compare-comb-with-BOIN.R` compares
[`sim_comb_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md)
with
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
by equality, and `compare-with-LinYin2017.R` sets the results beside
Tables 2 and 3 of Lin and Yin (2017), as INFO, since the package follows
the ‘BOIN’ package where it differs from the article. Neither keeps a
results file.

**BOIN-CS and BOIN-CE.** `reproduce_Chen2026.R` compares the design of
Lin and Yin on the full matrix (BOIN-C), BOIN-CS and BOIN-CE with Tables
S1 and S2 of the supplement of Chen et al. (2026), within four standard
errors plus the rounding. The values that differ come from a rule of the
program of the authors, which escalates to an eliminated combination
when it is the only candidate. The correct selections of Scenario 14,
where every combination is overly toxic, are INFO, because the article
counts them as 0. The BOIN-CB design of the article is not part of the
package.

| Part              | PASS | EXPLAINED | FAIL | INFO |
|:------------------|-----:|----------:|-----:|-----:|
| Table S1, BOIN-CS |   41 |         0 |    0 |    1 |
| Table S2, BOIN-CS |   42 |         0 |    0 |    0 |
| Table S1, BOIN-CE |   82 |         0 |    0 |    2 |
| Table S2, BOIN-CE |   82 |         2 |    0 |    0 |
| Table S1, BOIN-C  |   41 |         0 |    0 |    1 |
| Table S2, BOIN-C  |   39 |         3 |    0 |    0 |

**Waterfall.** `reproduce_Zhang2016.R` compares
[`sim_waterfall()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md)
with Tables IV, V and S1 of Zhang and Yuan (2016) with
`boin_compatible = TRUE`, the seed 6 and 1,000 trials, by equality with
the printed digits: the article was produced with these settings. The
default rules of the package, which keep the data of a subtrial that
ends without a candidate MTD, and the sample sizes of Table V are INFO.
`compare-waterfall-with-BOIN.R` compares every value of the output of
`BOIN::get.oc.comb(mtd.contour = TRUE)` in 20 settings, again by
equality.

| Part                                       | PASS | EXPLAINED | FAIL | INFO |
|:-------------------------------------------|-----:|----------:|-----:|-----:|
| Table IV, Waterfall                        |  178 |         0 |    0 |    0 |
| Table S1, Waterfall                        |  178 |         0 |    0 |    0 |
| Table V, Waterfall                         |   42 |         0 |    0 |   14 |
| Table IV, Waterfall (rules of the package) |    0 |         0 |    0 |  178 |
| Table S1, Waterfall (rules of the package) |    0 |         0 |    0 |  178 |
| Table V, Waterfall (rules of the package)  |    0 |         0 |    0 |   56 |

| Part                             | PASS | EXPLAINED | FAIL | INFO |
|:---------------------------------|-----:|----------:|-----:|-----:|
| Waterfall                        |  870 |         0 |    0 |    0 |
| Waterfall (rules of the package) |    0 |         0 |    0 |  870 |

## The BOIN-ET family

**BOIN-ET and TITE-BOIN-ET.** `reproduce_Takeda2018.R` compares the
boundaries and the decision tables of Table 2 of Takeda et al. (2018),
exactly, and the operating characteristics of Table 3, within four
standard errors plus 0.5 for the rounding. `reproduce_Takeda2020.R` does
the same for Table 2 of Takeda et al. (2020), whose simulations did not
wait for finished assessments (`min_completed_share = 0`).
`compare-with-boinet.R` compares
[`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md)
and
[`sim_tite_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md)
with `boinet_compatible = TRUE` with
[`boinet::boinet()`](https://rdrr.io/pkg/boinet/man/boinet.html) and
[`boinet::tite.boinet()`](https://rdrr.io/pkg/boinet/man/tite.boinet.html),
within four standard errors plus 0.05.

| Part                            | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------------|-----:|----------:|-----:|-----:|
| Boundaries                      |    3 |         0 |    0 |    0 |
| Table 2                         |   65 |         0 |    0 |    0 |
| Table 3                         |  152 |         0 |    4 |    0 |
| Table 3, scenario 11 as printed |    0 |         0 |    0 |   13 |

| Part                                          | PASS | EXPLAINED | FAIL | INFO |
|:----------------------------------------------|-----:|----------:|-----:|-----:|
| Table 2, TITE-BOIN-ET                         |  159 |         0 |    9 |    0 |
| Table 2, TITE-BOIN-ET, scenario 11 as printed |    0 |         0 |    0 |   14 |
| Table 2, BOIN-ET                              |  153 |         0 |    3 |    0 |
| Table 2, BOIN-ET, scenario 11 as printed      |    0 |         0 |    0 |   13 |

| Part         | PASS | EXPLAINED | FAIL | INFO |
|:-------------|-----:|----------:|-----:|-----:|
| BOIN-ET      |  312 |         0 |    0 |    0 |
| TITE-BOIN-ET |  196 |         0 |    0 |    0 |

Table 3 of Takeda et al. (2018) and Table 2 of Takeda et al. (2020)
print a response rate of 0.55 at the lowest dose of scenario 11, where
Figure 2 of both articles shows 0.05. The published results agree with
0.05, which the judged values use; with 0.55, listed for information, 27
of the 40 values of the scenario would fail. Of the values that fail,
listed at the end of this article, the early terminations, durations and
allocations of TITE-BOIN-ET in scenarios 8, 9, 10 and 12 of Takeda et
al. (2020) agree better with an exclusion of doses that uses only the
patients whose outcomes are known, which the article does not state. The
other values that fail are not explained.

**BF-BOIN-ET.** `reproduce_Takeda2025.R` compares BF-BOIN-ET-C and
BF-BOIN-ET-A with Tables 1 and 2 of Takeda et al. (2025) and, over
random scenarios, with Tables 3 and S8, within four standard errors plus
0.05, and `compare-with-bfboinet.R` compares
[`sim_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)
with
[`bfboinet::get.oc.backboinet()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet.html),
within four standard errors. The averages over random scenarios of the
article are not reproduced. The scenarios here come from
[`random_tox_resp_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md),
which follows the algorithm of Section 3.3 of the article step by step.

| Part                             | PASS | EXPLAINED | FAIL | INFO |
|:---------------------------------|-----:|----------:|-----:|-----:|
| Table 1 (30 days), BF-BOIN-ET-C  |   84 |         0 |    0 |    0 |
| Table 1 (30 days), BF-BOIN-ET-A  |   84 |         0 |    0 |    0 |
| Table 2 (60 days), BF-BOIN-ET-C  |   84 |         0 |    0 |    0 |
| Table 2 (60 days), BF-BOIN-ET-A  |   84 |         0 |    0 |    0 |
| Table 3 (30 days), BF-BOIN-ET-C  |    1 |         0 |   17 |    0 |
| Table 3 (30 days), BF-BOIN-ET-A  |    1 |         0 |   17 |    0 |
| Table 3 (60 days), BF-BOIN-ET-C  |    0 |         0 |   18 |    0 |
| Table 3 (60 days), BF-BOIN-ET-A  |    1 |         0 |   17 |    0 |
| Table S8 (30 days), BF-BOIN-ET-A |    2 |         0 |   16 |    0 |
| Table S8 (60 days), BF-BOIN-ET-A |    4 |         0 |   14 |    0 |

| Part                                         | PASS | EXPLAINED | FAIL | INFO |
|:---------------------------------------------|-----:|----------:|-----:|-----:|
| Example of bfboinet                          |   17 |         0 |    0 |    0 |
| Plateau                                      |   17 |         0 |    0 |    0 |
| Toxic                                        |   14 |         0 |    0 |    0 |
| Futile high doses                            |   20 |         0 |    0 |    0 |
| Plateau (uniform, exponential, suspend 0.33) |   17 |         0 |    0 |    0 |

**MAB-BOIN.** `reproduce_Kojima2026.R` compares the epsilon-greedy, the
upper confidence bound and the Thompson sampling algorithms with Tables
S3 to S6 of the supporting information of Kojima and Takeda (2026),
within four standard errors plus 0.05. The published values are those of
the rules of ‘bfboinet’ for the backfill doses (`safe_range = "below"`,
`require_response = TRUE`, `backfill_extension = 100`), which the judged
rows use. The rule that the article and its worked example state for the
safe doses, the default of the package, gives other numbers of patients
and other durations, and its rows are INFO. The percentage of patients
above the maximum tolerated dose counts from the dose with the true DLT
rate closest to the target, which is 0.35 in Scenarios 3 and 4. The
algorithm with a logistic model of the response rate is not part of the
package, because the article does not give the parameters of its prior
distribution or the method of sampling.

| Part                          | PASS | EXPLAINED | FAIL | INFO |
|:------------------------------|-----:|----------:|-----:|-----:|
| Table S3, rules of ‘bfboinet’ |  180 |         0 |    0 |    0 |
| Table S4, rules of ‘bfboinet’ |  180 |         0 |    0 |    0 |
| Table S5, rules of ‘bfboinet’ |  180 |         0 |    0 |    0 |
| Table S6, rules of ‘bfboinet’ |  180 |         0 |    0 |    0 |
| Table S3, rules of the text   |    0 |         0 |    0 |  180 |
| Table S4, rules of the text   |    0 |         0 |    0 |  180 |
| Table S5, rules of the text   |    0 |         0 |    0 |  180 |
| Table S6, rules of the text   |    0 |         0 |    0 |  180 |

**BOIN-ETC.** `reproduce_Kakizume2024.R` compares the allocation of the
three versions of BOIN-ETC with Table 3 and Tables S1 and S4 to S9 of
Kakizume et al. (2024), within four standard errors plus the rounding,
with the rules of the code of the authors for BOIN-ETC1
(`etc1_start = "below"`, `rule4 = "authors_code"`). The selection
percentages are INFO: the code estimates the DLT rates with
[`Iso::biviso()`](https://rdrr.io/pkg/Iso/man/biviso.html), whose
convergence decides between combinations that tie in the exact isotonic
regression of the package. `compare-with-BOINETC.R` runs the R code of
the authors with the random numbers of R after `set.seed(1234)`, which
gives the published values to the printed digits, and judges the
selection of the package on the same trials as INFO.

| Part                      | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------|-----:|----------:|-----:|-----:|
| Kakizume 2024 SI Table S2 |    0 |         0 |    0 |  408 |
| Kakizume 2024 SI Table S4 |  406 |         2 |    0 |    0 |
| Kakizume 2024 Table 3     |   60 |         0 |    0 |   30 |
| Kakizume 2024 SI Table S6 |   58 |         2 |    0 |   30 |
| Kakizume 2024 SI Table S7 |   60 |         0 |    0 |   30 |
| Kakizume 2024 SI Table S3 |    0 |         0 |    0 |  408 |
| Kakizume 2024 SI Table S5 |  408 |         0 |    0 |    0 |
| Kakizume 2024 SI Table S1 |   60 |         0 |    0 |   30 |
| Kakizume 2024 SI Table S8 |   59 |         1 |    0 |   30 |
| Kakizume 2024 SI Table S9 |   57 |         3 |    0 |   30 |

| Part                                  | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------------------|-----:|----------:|-----:|-----:|
| Kakizume 2024 SI Table S2             |  315 |         0 |    0 |    0 |
| Kakizume 2024 SI Table S4             |  314 |         1 |    0 |    0 |
| Kakizume 2024 Table 3                 |   72 |         0 |    0 |    0 |
| Copy of the selection of CALC.SUM()   |  144 |         0 |    0 |    0 |
| simFastBOIN on the trials of the code |    0 |         0 |    0 |  144 |
| Kakizume 2024 SI Table S6             |   68 |         4 |    0 |    0 |
| Kakizume 2024 SI Table S7             |   72 |         0 |    0 |    0 |
| Kakizume 2024 SI Table S3             |  295 |        20 |    0 |    0 |
| Kakizume 2024 SI Table S5             |  311 |         4 |    0 |    0 |
| Kakizume 2024 SI Table S1             |   72 |         0 |    0 |    0 |
| Kakizume 2024 SI Table S8             |   69 |         3 |    0 |    0 |
| Kakizume 2024 SI Table S9             |   69 |         3 |    0 |    0 |

**gBOIN-ET.** `reproduce_Takeda2022.R` compares the boundaries printed
in Takeda et al. (2022) and Table 1. The SAS program of the authors
draws one Bernoulli variate for every category and takes the highest
that comes up, so that the categories are not drawn with the
probabilities of Table S1; the judged rows simulate the probabilities
that the program draws, with the printed boundaries, the linear
fractional polynomial, `min_obd_sample = 6`, independent outcomes and
`boinet_compatible = TRUE`, within four standard errors plus half a unit
of the printed digit. The rows with the probabilities of Table S1 and
with the default rules are INFO. `compare-with-gboinet.R` compares
[`sim_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md)
with [`boinet::gboinet()`](https://rdrr.io/pkg/boinet/man/gboinet.html)
under four selection rules, within four standard errors plus 0.05.

| Part                                          | PASS | EXPLAINED | FAIL | INFO |
|:----------------------------------------------|-----:|----------:|-----:|-----:|
| Boundaries                                    |   12 |         0 |    0 |    0 |
| Table 1, gBOIN-ET                             |  119 |         4 |    7 |    0 |
| Table 1, gBOIN-ET (rules of the package)      |    0 |         0 |    0 |  130 |
| Table 1, gBOIN-ET (probabilities of Table S1) |    0 |         0 |    0 |  130 |

| Part                            | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------------|-----:|----------:|-----:|-----:|
| gBOIN-ET                        |  156 |         0 |    0 |    0 |
| gBOIN-ET (rules of the package) |    0 |         0 |    0 |  156 |

**TITE-gBOIN-ET.** `reproduce_Takeda2023.R` compares the boundaries
printed in Takeda et al. (2023) and Table 1 and Tables S2 to S6. The R
program of its supporting information, written again in C++ with the
random numbers of R, reproduces the summaries that the supporting
information holds for the program exactly. It differs from the article
and from ‘boinet’ in two points: where one dose has the highest mean
efficacy score among the current dose and its neighbors, it passes that
dose to [`sample()`](https://rdrr.io/r/base/sample.html), which then
draws from all doses up to it, and it excludes doses with the effective
numbers of patients. The published cells are judged with the rules of
‘boinet’, and those that these two points move out of the tolerance are
explained; the same simulations are also judged against the program
without the two points. `compare-with-tite-gboinet.R` compares
[`sim_tite_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md)
with
[`boinet::tite.gboinet()`](https://rdrr.io/pkg/boinet/man/tite.gboinet.html),
within four standard errors plus 0.05.

| Part | PASS | EXPLAINED | FAIL | INFO |
|:---|---:|---:|---:|---:|
| Boundaries | 3 | 0 | 0 | 0 |
| Table 1, TITE-gBOIN-ET | 28 | 32 | 0 | 0 |
| Tables S2 to S6, TITE-gBOIN-ET | 245 | 265 | 0 | 0 |
| Table 1, TITE-gBOIN-ET against the corrected program | 60 | 0 | 0 | 0 |
| Tables S2 to S6, TITE-gBOIN-ET against the corrected program | 510 | 0 | 0 | 0 |
| Table 1, TITE-gBOIN-ET (rules of the package) | 0 | 0 | 0 | 60 |
| Tables S2 to S6, TITE-gBOIN-ET (rules of the package) | 0 | 0 | 0 | 130 |

| Part                                 | PASS | EXPLAINED | FAIL | INFO |
|:-------------------------------------|-----:|----------:|-----:|-----:|
| TITE-gBOIN-ET                        |  168 |         0 |    0 |    0 |
| TITE-gBOIN-ET (rules of the package) |    0 |         0 |    0 |  168 |

**iBOIN-ET.** `reproduce_Zhao2023.R` compares the decisions of Table 2
of Zhao, Liu and Takeda (2023) for BOIN-ET, J-iBOIN-ET and M-iBOIN-ET,
exactly, and the simulations of Table 3 with those designs and the
robust versions J-iBOIN-ETR and M-iBOIN-ETR, within four standard errors
plus the rounding. Under the exclusion rules of the article many more
trials end without a dose than in Table 3, so the judged rows simulate
without exclusions, and the rows with the rules of the article are INFO.
The values that are explained follow a rule that ends the trial only
when the lowest dose is too toxic, which the article does not describe
and which was inferred from its values. The EffTox design of Table 3 is
not compared.

| Part | PASS | EXPLAINED | FAIL | INFO |
|:---|---:|---:|---:|---:|
| Table 2, BOIN-ET | 42 | 0 | 0 | 0 |
| Table 2, J-iBOIN-ET | 84 | 0 | 0 | 0 |
| Table 2, M-iBOIN-ET | 84 | 0 | 0 | 0 |
| Table 3, BOIN-ET | 106 | 4 | 0 | 0 |
| Table 3, J-iBOIN-ET | 105 | 5 | 0 | 0 |
| Table 3, M-iBOIN-ET | 106 | 4 | 0 | 0 |
| Table 3, J-iBOIN-ETR | 105 | 5 | 0 | 0 |
| Table 3, M-iBOIN-ETR | 106 | 4 | 0 | 0 |
| Table 3, BOIN-ET (exclusion rule of the article) | 0 | 0 | 0 | 110 |
| Table 3, J-iBOIN-ET (exclusion rule of the article) | 0 | 0 | 0 | 110 |
| Table 3, M-iBOIN-ET (exclusion rule of the article) | 0 | 0 | 0 | 110 |
| Table 3, J-iBOIN-ETR (exclusion rule of the article) | 0 | 0 | 0 | 110 |
| Table 3, M-iBOIN-ETR (exclusion rule of the article) | 0 | 0 | 0 | 110 |

**BOIN-MC.** `reproduce_TakedaKojima2026.R` compares BOIN-MC-1, with
backfilling, and BOIN-MC-2, without, with the supplementary tables of
Takeda and Kojima (2026), within four standard errors plus the rounding.
The judged rows use `boinmc_compatible = TRUE` and the settings of the
program of the authors, which differ from those stated in the article,
and the rows with the rules of the article, the default of the package,
are INFO. That program was run for this comparison, and it reproduces
its published tables. The values that are explained come from
combinations with equal isotonic estimates, which the program does not
recognize as tied, and from its seeds, which end in a cycle, so that
some cells rest on few different trials.

| Part | PASS | EXPLAINED | FAIL | INFO |
|:---|---:|---:|---:|---:|
| BOIN-MC-1, correct selection | 109 | 3 | 0 | 0 |
| BOIN-MC-1, averages of the trials | 72 | 0 | 0 | 0 |
| BOIN-MC-1 (rules of the article), correct selection | 0 | 0 | 0 | 12 |
| BOIN-MC-1 (rules of the article), averages of the trials | 0 | 0 | 0 | 36 |
| BOIN-MC-1, selection by dose | 178 | 2 | 0 | 0 |
| BOIN-MC-1, patients by dose | 180 | 0 | 0 | 0 |
| BOIN-MC-2, correct selection | 108 | 4 | 0 | 0 |
| BOIN-MC-2, averages of the trials | 71 | 1 | 0 | 0 |
| BOIN-MC-2 (rules of the article), correct selection | 0 | 0 | 0 | 12 |
| BOIN-MC-2 (rules of the article), averages of the trials | 0 | 0 | 0 | 36 |
| BOIN-MC-2, selection by dose | 179 | 1 | 0 | 0 |
| BOIN-MC-2, patients by dose | 180 | 0 | 0 | 0 |

**Two-stage design with backfill.** `reproduce_Takeda2026.R` compares
the futility and efficacy boundaries of Tables 1 and S4 of Takeda et
al. (2026), exactly, and the simulations of Tables 2 and 3 and of Tables
S2, S3 and S5 to S16 with `bfboinet_compatible = TRUE` and the published
boundaries, within four standard errors plus 0.05. The article was
produced with `get.oc.backboinet_rp2()` of the ‘bfboinet’ package, with
which the trials of this option agree one by one when both are fed with
the same random numbers. The rows with the rules of the text of the
article, the default of the package, are INFO, and so are the claims at
the end of stage 1, which the article does not define.

| Part                              | PASS | EXPLAINED | FAIL | INFO |
|:----------------------------------|-----:|----------:|-----:|-----:|
| Boundaries of Tables 1 and S4     |   35 |         1 |    0 |    0 |
| Proposed-E                        | 1596 |         0 |    0 |   20 |
| Proposed-E (rules of the article) |    0 |         0 |    0 |  348 |
| Proposed-U                        | 1596 |         0 |    0 |   20 |
| Proposed-U (rules of the article) |    0 |         0 |    0 |  348 |

## Utility-based designs

**BOIN12.** `reproduce_Lin2020.R` compares the desirability scores of
Table 3 of Lin et al. (2020), the boundaries of Figure 1, the example of
Section 6 of its supplement and a few values of Zhou et al. (2022), to
the printed digits, and the simulations of Figure 3 and Figures S3 and
S4 of the supplement, within three standard errors plus 0.05, with the
rules of the simulations of the article (`tie_break = "random"`,
`no_candidate = "stop"`, `explore_from = "admissible"`); the default
rules are INFO. `compare-with-escalation.R` compares
[`sim_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md)
with `escalation::get_boin12()` in nine scenarios, within four standard
errors; the values that differ are explained by the rules of
‘escalation’ when a dose becomes inadmissible.

| Part                    | PASS | EXPLAINED | FAIL | INFO |
|:------------------------|-----:|----------:|-----:|-----:|
| Lin 2020 Table 3        |  166 |         0 |    0 |    0 |
| Lin 2020 Figure 1       |    2 |         0 |    0 |    0 |
| Zhou 2022 Section 2.2.4 |    1 |         0 |    0 |    0 |
| Lin 2020 SI Section 6   |    6 |         0 |    0 |    0 |
| Zhou 2022 Table S.3     |    5 |         1 |    0 |    0 |
| Lin 2020 Figure 3       |   36 |         0 |    0 |   36 |
| Lin 2020 SI Figure S3   |   14 |         0 |    0 |   14 |
| Lin 2020 SI Figure S4   |   12 |         0 |    0 |   16 |

| Part           | PASS | EXPLAINED | FAIL | INFO |
|:---------------|-----:|----------:|-----:|-----:|
| Nine scenarios |   93 |         6 |    0 |    0 |

**TITE-BOIN12.** `reproduce_Zhou2022.R` compares the desirabilities and
estimates of Table S.3 of the supplement of Zhou et al. (2022) with
`pending_estimate = "marginal"`, to the printed digits, and the
simulations of Figure 3, within three standard errors plus half a unit
of the printed digit. The values of Equation (11) of the article and the
trial durations, whose accrual the article does not describe, are INFO.

| Part                              | PASS | EXPLAINED | FAIL | INFO |
|:----------------------------------|-----:|----------:|-----:|-----:|
| Zhou 2022 Table S.3               |   50 |         4 |    0 |    0 |
| Zhou 2022 Table S.3 (Equation 11) |    0 |         0 |    0 |   54 |
| Zhou 2022 Figure 3                |   71 |         0 |    1 |  108 |

**Comb-BOIN12 and TITE-Comb-BOIN12.** `reproduce_Lu2025.R` compares the
utilities of Tables 1 and 2 and Tables S2 and S3 of Lu et al. (2025) and
the tail probabilities of Figure S1, to the printed digits, and the
simulations of Figure 2, Figure S2 and Tables 3 and 4, within three
standard errors plus 0.05, with `obd_bound = "contour"` and, for
TITE-Comb-BOIN12, `pending_use = "utility"`. The selection percentages
of Tables 3 and 4, which differ from those of Figure 2 for the same
trials, and the durations are INFO. The values that fail are bars of
TITE-Comb-BOIN12, whose accrual and waiting rules the article does not
describe, and selection percentages of Comb-BOIN12, for a reason that
was not found.

| Part                 | PASS | EXPLAINED | FAIL | INFO |
|:---------------------|-----:|----------:|-----:|-----:|
| Lu 2025 Table 1      |  153 |         0 |    0 |    0 |
| Lu 2025 SI Table S2  |  288 |         0 |    0 |    0 |
| Lu 2025 Table 2      |  130 |         0 |    0 |    0 |
| Lu 2025 SI Table S3  |  240 |         0 |    0 |    0 |
| Lu 2025 SI Figure S1 |  164 |         0 |    0 |    0 |
| Lu 2025 Table 3      |   27 |         0 |    0 |   54 |
| Lu 2025 SI Figure S2 |  217 |         0 |   11 |    0 |
| Lu 2025 Figure 2     |  259 |         0 |   45 |   76 |
| Lu 2025 Table 4      |   30 |         0 |    0 |   60 |

**PKBOIN-12 and TITE-PKBOIN-12.** `reproduce_Sun2025.R` compares BOIN12,
PKBOIN-12, TITE-BOIN12 and TITE-PKBOIN-12 with Tables 1, 3 and 4 of Sun
and Tu (2025), within four standard errors plus 0.05 for the
simulations, with the lowest dose of the selection as in the program of
the authors (`pk_min_rule = "closest_below"`). The rule of the article,
the default of the package, and the durations, which the article does
not define, are INFO. The values that are explained come mostly from
Scenarios 13 and 14, where the program and the package differ in what
follows the exclusion of a dose.

| Part                                             | PASS | EXPLAINED | FAIL | INFO |
|:-------------------------------------------------|-----:|----------:|-----:|-----:|
| Table 1, TITE-PKBOIN-12                          |   12 |         1 |    0 |    0 |
| Table 3, BOIN12                                  |  178 |         4 |    0 |   14 |
| Table 3, PKBOIN-12                               |  178 |         4 |    0 |   14 |
| Table 3, TITE-BOIN12                             |  177 |         5 |    0 |   14 |
| Table 3, TITE-PKBOIN-12                          |  176 |         6 |    0 |   14 |
| Table 3, PKBOIN-12 (PK rule of the article)      |    0 |         0 |    0 |  182 |
| Table 3, TITE-PKBOIN-12 (PK rule of the article) |    0 |         0 |    0 |  182 |
| Table 4, BOIN12                                  |   70 |         0 |    0 |    0 |
| Table 4, PKBOIN-12                               |   66 |         4 |    0 |    0 |

**U-BOIN.** There is no reference implementation. `reproduce_Zhou2019.R`
compares the boundaries of Table 2 and Table S2 of Zhou, Lee and Yuan
(2019), the utility tables S4 to S6 of its supporting information and
the true utilities, to the printed digits, and the simulations of Table
3 and Tables S8 and S9, within four standard errors plus half a unit of
the printed digit, with the rates of Scenario 7 of Table S8 for Scenario
7 of Table 3 and with s1 = 12 for Table S8, with which the published
results agree. The admissibility of Tables S4 to S6 is judged with the
default prior and with `prior_resp = c(0.05, 0.05)`, which reproduces
it, and the simulations with the printed rates and with the s1 = 9 of
the text are judged as well.

| Part                                              | PASS | EXPLAINED | FAIL | INFO |
|:--------------------------------------------------|-----:|----------:|-----:|-----:|
| Table 2, BOIN                                     |   11 |         1 |    0 |    0 |
| Table S2, U-BOIN                                  |   72 |         0 |    0 |    0 |
| Table S4, U-BOIN, efficacy prior Beta(0.05, 0.05) |   20 |         0 |    0 |    0 |
| Table S4, U-BOIN                                  |   30 |         3 |    0 |    0 |
| Table S5, U-BOIN, efficacy prior Beta(0.05, 0.05) |   84 |         0 |    0 |    0 |
| Table S5, U-BOIN                                  |  126 |         4 |    0 |    0 |
| Table S6, U-BOIN, efficacy prior Beta(0.05, 0.05) |  219 |         0 |    0 |    0 |
| Table S6, U-BOIN                                  |  318 |         5 |    0 |    0 |
| Table 3, U-BOIN                                   |  128 |         0 |    0 |    0 |
| Table 3, U-BOIN, rates of Table 3 as printed      |    4 |         7 |    0 |    0 |
| Table S9, U-BOIN                                  |  128 |         0 |    0 |    0 |
| Table S8, U-BOIN                                  |  128 |         0 |    0 |    0 |
| Table S8, U-BOIN, s1 = 9 as in the text           |   72 |        16 |    0 |    0 |

## Paired simulation

With `paired = TRUE` the designs treat the same simulated patients, the
potential outcome simulation of Sweeting et al. (2025), and
[`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
estimates the difference between designs. `reproduce_Sweeting2025.R`
compares the BOIN design with Table 2 of the article, whose values are
exact and rounded to whole percentages. The other rows are the
comparison of two variants of BOIN12 in Section 4.4 and in Web Table A3.
They are INFO, because the article uses the BOIN12 design of the
‘escalation’ package, which departs from Lin et al. (2020) in the rules
listed at the top of the script.

| Part         | PASS | EXPLAINED | FAIL | INFO |
|:-------------|-----:|----------:|-----:|-----:|
| Table 2      |   20 |         0 |    0 |    0 |
| Section 4.4  |    0 |         0 |    0 |    9 |
| Web Table A3 |    0 |         0 |    0 |   36 |

The trials of every design with paired patients were also compared with
a separate generation of the latent variables in Python, count by count,
and with trials without pairing in distribution, and the standard errors
of
[`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
with the variation of the differences over repeated simulations.

## Random scenarios

[`sim_random_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
simulates a design over many scenarios in one call. For every simulation
function of the package, its trials were compared with those of one call
per scenario for the same patients: the dose selected, the numbers of
patients, DLTs and responses and the duration of every trial are the
same, and the averages agree with a separate calculation. The generators
were compared with programs in Python that follow the descriptions in
the articles with rejection loops, by Kolmogorov-Smirnov tests of every
DLT and response probability, with no difference beyond chance. The
published averages over random scenarios are part of
`reproduce_Liu2015.R`, `reproduce_Fu2025.R` and
`reproduce_Takeda2025.R`, described above.

## Values that are explained

The rows of `inst/validation/explained.csv`, grouped by script and
reason.

| Script | Values | Reason |
|:---|---:|:---|
| reproduce_Zhou2021.R | 6 | The risk of overdosing of the same row, which also counts the patients above the MTD, is reproduced, and the published value agrees with the percentage of patients treated at doses whose true DLT probability exceeds 0.40 (column alternative of reproduce_Zhou2021.csv: about 6.4 and 5.9 for BOIN, 3.8 and 0.4 for iBOIN and iBOINR in Scenarios 2 and 10, against published 6.0, 5.4, 3.6 and 0.6). In the other eight scenarios the doses above the MTD are the doses above 0.40, and the values are reproduced |
| reproduce_Mu2019.R | 1 | The published 8.5 patients at dose 4 appear to be a misprint of 7.5 (reproduced: about 7.47; ‘UnifiedDoseFinding’: about 7.49), the counterpart of the misprint of 2.7 at dose 1: the published row sums to 30.0, and 3.7 at dose 1 and 7.5 at dose 4 keep that sum and lie within the allowance |
| reproduce_Mu2019.R | 1 | The published average of 2.7 patients at dose 1 is impossible: every trial starts at dose 1 with a cohort of three, so that the average is at least 3 (reproduced: about 3.65). The published row sums to 30.0, so that another cell of the row must be off as well: dose 4, printed as 8.5 (reproduced: about 7.47), appears to be a misprint of 7.5, and 3.7 and 7.5 keep the sum of 30.0 and lie within the allowance |
| reproduce_Mu2019.R | 1 | The published row of selection proportions sums to 0.91 (0.91 at dose 2 and 0.00 elsewhere) although 4.1 patients are treated at dose 3 on average and no trial is reported as stopped early; the reproduced value is about 9.9, which completes the row to 100. The printed 0.00 appears to be a misprint of 0.09 |
| reproduce_Zhao2025.R | 1 | The article compares the difference between the response rates with the margin of 0.05 in double precision, in which some differences equal to 0.05, such as 8/20 - 7/20, count as larger and select the higher dose. simFastBOIN compares with a small tolerance, so that a difference equal to the margin selects the lower dose. Without the tolerance the same trials give 65.3, within the tolerance of the published value |
| reproduce_Zhao2025.R | 1 | The article compares the difference between the response rates with the margin of 0.05 in double precision, in which some differences equal to 0.05, such as 8/20 - 7/20, count as larger and select the higher dose. simFastBOIN compares with a small tolerance, so that a difference equal to the margin selects the lower dose. Without the tolerance the same trials give 66.8, within the tolerance of the published value |
| reproduce_Zhao2025.R | 1 | The published utility is that of a DLT rate of 0.42, the third dose of Scenario 1 of Table 3. With the 0.40 of Table S6 the utility is 45.2, and the simulated values of Table S8 agree better with 0.40 |
| reproduce_Zhao2025.R | 1 | The published values of this scenario belong to a response rate of 0.152 at the lowest dose, that of Scenario 2, and not to the 0.181 of Tables S6 and S7. With 0.152 simFastBOIN gives 44.0 patients and a duration of 18.4 months |
| reproduce_Zhao2025.R | 1 | The published values of this scenario belong to a response rate of 0.152 at the lowest dose, that of Scenario 2, and not to the 0.181 of Tables S6 and S7. With 0.152 simFastBOIN gives 71.5 |
| reproduce_Zhao2025.R | 1 | The published values of this scenario belong to a response rate of 0.152 at the lowest dose, that of Scenario 2, and not to the 0.181 of Tables S6 and S7. With 0.152 simFastBOIN gives 72.0 |
| reproduce_Chen2026.R | 1 | The authors’ program escalates to an eliminated combination when the set or the edge of the matrix offers no other, so more patients are treated at overly toxic combinations than under the rule of the article. With that rule, written again in Python (10000 trials), the value is 10.4, against 9.6 with the rule of the article |
| reproduce_Chen2026.R | 1 | The authors’ program escalates to an eliminated combination when the set or the edge of the matrix offers no other, so more patients are treated at overly toxic combinations than under the rule of the article. With that rule, written again in Python (10000 trials), the value is 11.0, against 10.0 with the rule of the article |
| reproduce_Chen2026.R | 1 | The authors’ program escalates to an eliminated combination when the set or the edge of the matrix offers no other, so more patients are treated at overly toxic combinations than under the rule of the article. With that rule, written again in Python (10000 trials), the value is 7.7, against 7.4 with the rule of the article |
| reproduce_Chen2026.R | 1 | The authors’ program escalates to an eliminated combination when the set or the edge of the matrix offers no other, so more patients are treated at overly toxic combinations than under the rule of the article. With that rule, written again in Python (10000 trials), the value is 8.0, against 7.5 with the rule of the article |
| reproduce_Chen2026.R | 1 | The authors’ program escalates to an eliminated combination when the set or the edge of the matrix offers no other, so more patients are treated at overly toxic combinations than under the rule of the article. With that rule, written again in Python (10000 trials), the value is 8.7, against 8.1 with the rule of the article |
| reproduce_Kakizume2024.R | 2 | Tables S8 and S9 apply other utility scores to the trials of Table S1, so that their %nODC and \#N are those of Table S1: Table S1 and Table S8 give a %nODC of 39.8 and a \#N of 54.6 for this setting. Table S9 prints 54.6 as %nODC and, as \#N, 38.6, the \#N of the same scenario and design with n_stop = 6 (Table 3). |
| reproduce_Kakizume2024.R | 1 | Tables S6 and S7 apply other utility scores to the trials of Table 3, so that their %nODC and \#N are those of Table 3: Table 3 and Table S7 give 17.8 for this setting. The value 26.1 is the \#N of the same scenario and design with n_stop = 9 (Table S1). |
| reproduce_Kakizume2024.R | 1 | Tables S6 and S7 apply other utility scores to the trials of Table 3, so that their %nODC and \#N are those of Table 3: Table 3 and Table S7 give 22.3 for this setting. The value 32.1 is the \#N of the same scenario and design with n_stop = 9 (Table S1). |
| reproduce_Kakizume2024.R | 1 | Tables S8 and S9 apply other utility scores to the trials of Table S1, so that their %nODC and \#N are those of Table S1: Table S1 and Table S8 give 22.9 for this setting, and 222.9 is not a percentage. |
| reproduce_Kakizume2024.R | 1 | Tables S8 and S9 apply other utility scores to the trials of Table S1, so that their %nODC and \#N are those of Table S1: Table S1 and Table S9 give 60.3 for this setting. The row of Table S8 (60.3 / 58.3 / 26.4) appears shifted: 58.3 is the %nODC of the same scenario and design with n_stop = 6 (Table 3). |
| reproduce_Kakizume2024.R | 1 | The mean numbers of patients of this row of Table S4 add up to 40.24, whereas \#N of Table 3 is 39.2 for the same trials; with 2.81 at A3B3 they add up to 39.24. |
| reproduce_Kakizume2024.R | 1 | The mean numbers of patients of this row of Table S4 add up to 45.61, whereas \#N of Table 3 is 45.3 for the same trials; with 1.14 at A2B5 they add up to 45.31. A translation of the code of the authors into Python, fed with the random numbers of R after set.seed(1234), gives 1.137 at A2B5 and every other value of the run to the printed digits. |
| compare-with-BOINETC.R | 10 | In Table S3, levels 1 and 2 of drug A of BOIN-ETC2 for this scenario are the selection percentages of BOIN-ETC3 of the code of the authors (all 10 agree to the printed digits); level 3 and the %ODC of Table S1 (80.6) agree with BOIN-ETC2 of the code. |
| compare-with-BOINETC.R | 10 | In Table S3, levels 1 and 2 of drug A of BOIN-ETC3 for this scenario agree neither with BOIN-ETC2 nor with BOIN-ETC3 of the code of the authors, whose BOIN-ETC3 values for them are printed in the row of BOIN-ETC2; level 3 and the %ODC of Table S1 (77.9) agree with BOIN-ETC3 of the code. |
| compare-with-BOINETC.R | 2 | Tables S8 and S9 apply other utility scores to the trials of Table S1, so that their %nODC and \#N are those of Table S1: Table S1 and Table S8 give a %nODC of 39.8 and a \#N of 54.6 for this setting. Table S9 prints 54.6 as %nODC and, as \#N, 38.6, the \#N of the same scenario and design with n_stop = 6 (Table 3). |
| compare-with-BOINETC.R | 1 | 80.3 is the %ODC of Table S1 (utility 100-40-60-0) for the same trials. The code of the authors gives 78.8 for this utility, and its %ODC for the other two utilities agrees with Tables S1 and S9. |
| compare-with-BOINETC.R | 1 | A translation of the code of the authors into Python, fed with the random numbers of R after set.seed(1234), gives 3.036 at A2B2 and every other value of the run to the printed digits except A2B1, whose published value is a misprint (the row then adds up to \#N of Table S1); the published 3.05 appears to be a misprint as well. |
| compare-with-BOINETC.R | 1 | A translation of the code of the authors into Python, fed with the random numbers of R after set.seed(1234), gives 6.762 at A1B5 and every other value of the run to the printed digits, including \#N and %nODC of Table S1; the published 6.79 appears to be a misprint. |
| compare-with-BOINETC.R | 1 | A translation of the code of the authors into Python, fed with the random numbers of R after set.seed(1234), gives 7.317 at A1B4 and every other value of the run to the printed digits, including \#N and %nODC of Table S1; the published 7.31 appears to be a misprint. |
| compare-with-BOINETC.R | 1 | Tables S6 and S7 apply other utility scores to the trials of Table 3, so that their %nODC and \#N are those of Table 3: Table 3 and Table S7 give 17.8 for this setting. The value 26.1 is the \#N of the same scenario and design with n_stop = 9 (Table S1). |
| compare-with-BOINETC.R | 1 | Tables S6 and S7 apply other utility scores to the trials of Table 3, so that their %nODC and \#N are those of Table 3: Table 3 and Table S7 give 22.3 for this setting. The value 32.1 is the \#N of the same scenario and design with n_stop = 9 (Table S1). |
| compare-with-BOINETC.R | 1 | Tables S8 and S9 apply other utility scores to the trials of Table S1, so that their %nODC and \#N are those of Table S1: Table S1 and Table S8 give 22.9 for this setting, and 222.9 is not a percentage. |
| compare-with-BOINETC.R | 1 | Tables S8 and S9 apply other utility scores to the trials of Table S1, so that their %nODC and \#N are those of Table S1: Table S1 and Table S9 give 60.3 for this setting. The row of Table S8 (60.3 / 58.3 / 26.4) appears shifted: 58.3 is the %nODC of the same scenario and design with n_stop = 6 (Table 3). |
| compare-with-BOINETC.R | 1 | The mean numbers of patients of this row of Table S4 add up to 45.61, whereas \#N of Table 3 is 45.3 for the same trials; with 1.14 at A2B5 they add up to 45.31. A translation of the code of the authors into Python, fed with the random numbers of R after set.seed(1234), gives 1.137 at A2B5 and every other value of the run to the printed digits. |
| compare-with-BOINETC.R | 1 | The mean numbers of patients of this row of Table S5 add up to 26.21, whereas \#N of Table S1 is 26.1 for the same trials; with the values of the code at A2B1 (7.66) and A2B2 (3.04) they add up to 26.10. A translation of the code of the authors into Python, fed with the random numbers of R after set.seed(1234), gives 7.656 at A2B1 and every other value of the run to the printed digits except A2B2. |
| compare-with-BOINETC.R | 1 | The row of Table S6 (17.8 / 58.3 / 18.0) appears shifted: 17.8 is the \#N of the same scenario with BOIN-ETC2 and n_stop = 6 (Table 3), whereas the code of the authors gives a %ODC of 81.4 for these trials and this utility, and its %ODC for the other two utilities agrees with Tables 3 and S7 (81.4 and 90.8). |
| compare-with-BOINETC.R | 1 | The row of Table S6 (80.3 / 59.6 / 26.1) takes 80.3 and 26.1 from Table S1 (n_stop = 9, utility 100-40-60-0) for the same scenario and design. The code of the authors gives a %ODC of 78.7 for these trials and this utility, and its %ODC for the other two utilities agrees with Tables 3 and S7. |
| compare-with-BOINETC.R | 1 | The row of Table S8 (60.3 / 58.3 / 26.4) appears shifted: 60.3 is the %nODC of these trials (Tables S1 and S9), whereas the code of the authors gives a %ODC of 79.3 for these trials and this utility, and its %ODC for the other two utilities agrees with Tables S1 and S9. |
| reproduce_TakedaKojima2026.R | 2 | The published program draws the seed of a subtrial from the random numbers left by the previous subtrial and restarts the generator with it, so that the seeds end in a cycle: 3000 trials of its combination part in this scenario, started at A1, used 268 different seeds, the last 1000 only 29. The published cells rest on few different trials with drug B, so that their error is larger than that of 10000 independent trials. With a seed of its own for every trial of this part, the program and simFastBOIN agree: a response rate above 0.7 at (A1, B1), after which this combination tends to be selected, in 4.6% of the trials of both, but in 12% (8000 trials) with the chained seeds |
| reproduce_TakedaKojima2026.R | 2 | The published program draws the seed of a subtrial from the random numbers left by the previous subtrial and restarts the generator with it, so that the seeds end in a cycle: 3000 trials of its combination part in this scenario, started at A1, used 499 different seeds, the last 1000 only 378. The published cells rest on few different trials with drug B, so that their error is larger than that of 10000 independent trials. With a seed of its own for every trial of this part, the program and simFastBOIN agree |
| reproduce_TakedaKojima2026.R | 1 | The difference comes from the simulation error on both sides. 200000 trials of simFastBOIN give 38.1. The seeds of the subtrials of the published program are chained and end in a cycle (300 trials of its combination part in this scenario, started at A4, used 60 different seeds for 575 subtrials), so that its error is larger than that of 10000 independent trials, and four runs of 250 trials of the program gave 34.8 to 40.4, 37.5 on average |
| reproduce_TakedaKojima2026.R | 1 | The published program takes the MTD of a level of drug B as the last combination whose distance to 0.30 equals the smallest one exactly. The estimates come from an iterative fit, Iso::biviso(), with errors of about 1e-8, so that pooled combinations, which have the same estimate, are not recognized as tied and a lower one is taken. simFastBOIN takes the highest of the combinations within 1e-8. Applying the steps of the program to the 10000 simulated trials gives 84.8 instead of 88.0 (published 85.0) |
| reproduce_TakedaKojima2026.R | 1 | The published program takes the MTD of a level of drug B as the last combination whose distance to 0.30 equals the smallest one exactly. The estimates come from an iterative fit, Iso::biviso(), with errors of about 1e-8, so that pooled combinations, which have the same estimate, are not recognized as tied and a lower one is taken. simFastBOIN takes the highest of the combinations within 1e-8. Applying the steps of the program to the 10000 simulated trials gives 86.6 instead of 89.4 (published 86.2) |
| reproduce_TakedaKojima2026.R | 1 | The published program takes the MTD of a level of drug B as the last combination whose distance to 0.30 equals the smallest one exactly. The estimates come from an iterative fit, Iso::biviso(), with errors of about 1e-8, so that pooled combinations, which have the same estimate, are not recognized as tied and a lower one is taken. simFastBOIN takes the highest of the combinations within 1e-8. Applying the steps of the program to the 10000 simulated trials gives 91.5 instead of 93.9 (published 91.4) |
| reproduce_TakedaKojima2026.R | 1 | The published program takes the MTD of a level of drug B as the last combination whose distance to 0.30 equals the smallest one exactly. The estimates come from an iterative fit, Iso::biviso(), with errors of about 1e-8, so that pooled combinations, which have the same estimate, are not recognized as tied and a lower one is taken. simFastBOIN takes the highest of the combinations within 1e-8. Applying the steps of the program to the 10000 simulated trials gives 91.5 instead of 94.2 (published 91.0) |
| reproduce_TakedaKojima2026.R | 1 | The published program takes the MTD of a level of drug B as the last combination whose distance to 0.30 equals the smallest one exactly. The estimates come from an iterative fit, Iso::biviso(), with errors of about 1e-8, so that pooled combinations, which have the same estimate, are not recognized as tied and a lower one is taken. simFastBOIN takes the highest of the combinations within 1e-8. Applying the steps of the program to the 10000 simulated trials gives 92.4 instead of 97.1 (published 91.8) |
| reproduce_TakedaKojima2026.R | 1 | The published program takes the MTD of a level of drug B as the last combination whose distance to 0.30 equals the smallest one exactly. The estimates come from an iterative fit, Iso::biviso(), with errors of about 1e-8, so that pooled combinations, which have the same estimate, are not recognized as tied and a lower one is taken. simFastBOIN takes the highest of the combinations within 1e-8. Applying the steps of the program to the 10000 simulated trials gives 92.5 instead of 96.9 (published 92.9) |
| reproduce_Takeda2022.R | 2 | The SAS program of the authors sorts the 36 fractional polynomials by the first value of the fit table of PROC GENMOD, the deviance, in descending order and takes the first, the model with the largest deviance; the article and the package take the best-fitting model. A transcription of the program in Python gives about 5.6 for dose 2 and 13.2 for dose 6 with the largest deviance, within the allowance (published 4 and 14), and about 6.2 and 10.7 with the smallest, as the package (about 6.5 and 10.3) |
| reproduce_Takeda2022.R | 1 | The difference is at the edge of the allowance (about 2.5 against a published 1, allowance about 1.5). A transcription of the SAS program of the authors in Python gives about 1.9 (10,000 trials), within the allowance. The program differs from the package in the points listed in inst/reproduce/reproduce_Takeda2022.R (no posterior probability rules during the trial or at the selection, the fractional polynomial with the largest deviance); which of them accounts for this cell was not isolated |
| reproduce_Takeda2022.R | 1 | The SAS program of the authors has no posterior probability rules. It ends a trial at the lowest dose when the design would stay or de-escalate there and the mean efficacy score is at most half the target or the toxicity score reaches a count boundary, and it recommends no dose when no dose up to the MTD has six patients; the package ends a trial when its posterior probability rules, those of ‘boinet’ (Pr(mean toxicity score \> target) \> 0.95 or Pr(mean efficacy score \> 0.6 target_resp) \< 0.01), exclude every dose, which happens less often here (about 0.6 against a published 2). A transcription of the program in Python gives about 1.7 (10,000 trials), within the allowance |
| reproduce_Takeda2023.R | 297 | The program of the supporting information of the article passes the dose with the highest mean efficacy score to sample(), which draws from all doses up to it when it is a single dose, and excludes doses with the effective numbers of patients; neither is in the article or in boinet::tite.gboinet(). A transcription of the program reproduces all its published summaries exactly, and with these two points removed it gives the value of the package within simulation error (row ‘TITE-gBOIN-ET against the corrected program’) |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 18.5, against 28.3 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 18.7, against 28.3 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 19.3, against 0.1 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 19.4, against 0.1 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 2.8, against 0.3 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 6.5, against 0.2 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 6.5, against 0.4 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 75.0, against 94.7 without any exclusion |
| reproduce_Zhao2023.R | 2 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and the optimal dose is still selected after such an end, although BOIN-ET selects none. With that rule, written again in Python (20000 trials), the value is 76.1, against 94.4 without any exclusion |
| reproduce_Zhao2023.R | 1 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and no optimal dose is selected after such an end by BOIN-ET, although the iBOIN-ET designs select one. With that rule, written again in Python (20000 trials), the value is 14.6, against 22.8 without any exclusion |
| reproduce_Zhao2023.R | 1 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and no optimal dose is selected after such an end by BOIN-ET, although the iBOIN-ET designs select one. With that rule, written again in Python (20000 trials), the value is 41.0, against 0.9 without any exclusion |
| reproduce_Zhao2023.R | 1 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and no optimal dose is selected after such an end by BOIN-ET, although the iBOIN-ET designs select one. With that rule, written again in Python (20000 trials), the value is 41.5, against 80.7 without any exclusion |
| reproduce_Zhao2023.R | 1 | The published numbers follow a rule that the article does not describe and that was inferred from them: a trial ends when Pr(DLT probability \< 0.30) is below about 0.2, not 0.10, at the lowest dose while it is the current dose, no other exclusion is applied, and no optimal dose is selected after such an end by BOIN-ET, although the iBOIN-ET designs select one. With that rule, written again in Python (20000 trials), the value is 9.0, against 0.9 without any exclusion |
| reproduce_Takeda2026.R | 1 | The program of the authors searches the parameters of the boundaries by simulation, and the package computes the type I error rate and the power exactly. The published boundaries have an exact type I error rate of 0.0965 and those of the package of 0.0978, both below 0.10, with the same power of 0.9893 to four decimals |
| reproduce_Lin2020.R | 1 | Six patients with two DLTs and three responses give 0.191. The same row of Table S.3 reports a response rate of 0.50 for dose 4, whose three patients had no response, so the row appears to hold a misprint |
| compare-with-escalation.R | 6 | Doses 1 and 2 have low response rates and become inadmissible. The rules of ‘escalation’ (admissibility of the neighbouring doses only, de-escalation to the dose below whatever its data, end of the trial when no neighbouring dose is admissible, OBD selected without the admissibility check) were written again in Python and give the values of ‘escalation’ within simulation error, and the rules of simFastBOIN written in Python give those of sim_boin12() (8000 trials each; Scenario 2: DL1 20.8 and 14.8, DL3 19.1 and 27.3, no OBD 13.0 and 4.7; Scenario 4: no OBD 1.3 and 0.4) |
| reproduce_Zhou2022.R | 3 | Table 2 gives 0.118 when a pending outcome is replaced by pi_hat and 0.117 by Equation (11), with pi_hat = (0.43, 0.44). The table reports pi_hat = (0.37, 0.55), but at day 315 two responses are observed and two patients have completed the response window without response at dose 3, so that pi_E is at most 0.50 whatever the convention; the row was computed from data other than Table 2 |
| reproduce_Zhou2022.R | 1 | The three patients at dose 4 had no response, so pi_E is 0. The value 0.56 repeats that of dose 3, as in the BOIN12 row of the same analysis, and appears to be a misprint |
| reproduce_Sun2025.R | 2 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 85.4, against 88.9 in the package |
| reproduce_Sun2025.R | 1 | Misprint: 4 (1 / 0.4189 - 1) = 5.55, the value printed for 4 DLTs with 12 and with 15 patients |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 4.7, against 4.6 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 4.9, against 4.8 in the package. The rule accounts for a small part of the difference, and the rest lies within the simulation error |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 8.0, against 8.1 in the package. The rule accounts for a small part of the difference, and the rest lies within the simulation error |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 4.3, against 3.9 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 7.7, against 6.9 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 85.3, against 89.0 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 85.6, against 89.4 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 85.7, against 89.4 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 85.8, against 88.6 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: after an exclusion it takes the nearest remaining doses, and also a dose that it has just excluded for its PK value, as candidates for the next cohort. With its rules, written again in Python (20000 trials), the value is 9.3, against 6.9 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: among doses with the same isotonic DLT rate above the limit it takes the lowest one as the MTD, and with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 0.7, against 2.0 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: among doses with the same isotonic DLT rate above the limit it takes the lowest one as the MTD, and with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 23.7, against 22.7 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: among doses with the same isotonic DLT rate above the limit it takes the lowest one as the MTD, and with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 3.7, against 8.8 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: among doses with the same isotonic DLT rate above the limit it takes the lowest one as the MTD, and with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 44.2, against 35.6 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: among doses with the same isotonic DLT rate above the limit it takes the lowest one as the MTD. With its rules, written again in Python (20000 trials), the value is 3.1, against 8.2 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: among doses with the same isotonic DLT rate above the limit it takes the lowest one as the MTD. With its rules, written again in Python (20000 trials), the value is 39.4, against 33.9 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 23.8, against 22.1 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 43.2, against 37.9 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors differs from the package: with pending outcomes it compares the estimated number of DLTs with the whole-number limits of the exclusion rule. Other rules, such as the decision after the last cohort without waiting for every outcome, matter less. With its rules, written again in Python (20000 trials), the value is 51.7, against 56.9 in the package |
| reproduce_Sun2025.R | 1 | The program of the authors, run with its own seeds 1 to 2000, gives 14.8 for PKBOIN-12 with the probabilities of Table 2, so that the published value does not follow from them |
| reproduce_Sun2025.R | 1 | The program of the authors, run with its own seeds 1 to 2000, gives 14.8 for PKBOIN-12 with the probabilities of Table 2, so that the published value does not follow from them. With the rules of the program for TITE-PKBOIN-12, written again in Python, the value is 14.7 |
| reproduce_Zhou2019.R | 16 | The supporting information gives s1 = 9 for Table S8, but its U-BOIN-CD rows agree with s1 = 12, which the rows of the design U-BOIN use. |
| reproduce_Zhou2019.R | 12 | Tables S4 to S6 mark a dose without any response inadmissible, which the efficacy prior Beta(0.05, 0.05) reproduces (rows U-BOIN, efficacy prior Beta(0.05, 0.05)). The simulations of the article agree with the default Beta(1, 1) prior, under which these counts are admissible. |
| reproduce_Zhou2019.R | 7 | The results of Scenario 7 of Table 3 agree with the rates of Scenario 7 of Table S8 (DLT 0.03, 0.08, 0.25, 0.40, 0.55; efficacy 0.05, 0.25, 0.35, 0.40, 0.45), not with the rates printed in Table 3; the rows of the design U-BOIN use the rates of Table S8. |
| reproduce_Zhou2019.R | 1 | The article prints 0.358, the value common in the BOIN literature; lambda_d for the target 0.30 is 0.35852, which rounds to 0.359. |

## Values that fail

The 200 values that fail, by script. For Kojima et al. (2024), Mu et
al. (2019), Takeda et al. (2022) and Zhou et al. (2022) no reason was
found; for Liu and Yuan (2015), Takeda et al. (2018), (2020) and (2025)
and Lu et al. (2025) the sections above describe them.

| Script | Value | Published | Reproduced | Tolerance |
|:---|:---|:---|:---|:---|
| reproduce_Liu2015.R | Table 3, local BOIN, Patients at the MTD (%) | 43.4 | 40.61 | 1.14 |
| reproduce_Liu2015.R | Table 3, local BOIN, Risk of poor allocation (%) | 18 | 15.48 | 1.57 |
| reproduce_Mu2019.R | gBOIN, Scenario 1, Patients DL3 | 8.4 | 9.358 | 0.495 |
| reproduce_Mu2019.R | gBOIN, Scenario 1, Patients DL5 | 3.7 | 2.872 | 0.345 |
| reproduce_Mu2019.R | gBOIN, Scenario 2, Selection (%) DL2 | 0 | 1.26 | 1.092 |
| reproduce_Mu2019.R | gBOIN, Scenario 3, Selection (%) DL1 | 2 | 4.19 | 1.796 |
| reproduce_Mu2019.R | gBOIN, Scenario 3, Selection (%) DL5 | 0 | 1.36 | 1.115 |
| reproduce_Mu2019.R | gBOIN, Scenario 4, Patients DL2 | 9 | 9.961 | 0.571 |
| reproduce_Mu2019.R | gBOIN, Scenario 4, Patients DL3 | 10.8 | 9.492 | 0.543 |
| reproduce_Mu2019.R | gBOIN, Scenario 6, Selection (%) DL2 | 29 | 23.13 | 3.785 |
| reproduce_Mu2019.R | gBOIN, Scenario 6, Patients DL3 | 1.7 | 1.402 | 0.29 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Selection (%) DL3 | 3 | 5.79 | 2.034 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Selection (%) DL4 | 71 | 76.32 | 3.796 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Selection (%) DL5 | 23 | 15.51 | 3.451 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Patients DL3 | 5 | 5.638 | 0.47 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Patients DL4 | 13.3 | 13.91 | 0.602 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Patients DL5 | 3.8 | 2.777 | 0.359 |
| reproduce_Mu2019.R | gBOIN, Scenario 10, Patients DL6 | 1.3 | 0.989 | 0.236 |
| reproduce_Kojima2024.R | target 0.25, ABOIN, Scenario 1, SS | 14.75 | 14.95 | 0.13 |
| reproduce_Kojima2024.R | target 0.25, BOIN, Scenario 1, MTD_DL4 | 0.49 | 1.01 | 0.49 |
| reproduce_Kojima2024.R | target 0.25, BOIN, Scenario 1, MTD_DL5 | 99.39 | 98.81 | 0.54 |
| reproduce_Takeda2018.R | Scenario 2, allocation, 2 | 5 | 3.87 | 0.98 |
| reproduce_Takeda2018.R | Scenario 4, allocation, 2 | 5 | 3.98 | 0.99 |
| reproduce_Takeda2018.R | Scenario 5, allocation, 1 | 4 | 3.17 | 0.64 |
| reproduce_Takeda2018.R | Scenario 12, allocation, 1 | 4 | 6.83 | 1.25 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 5, allocation, 1 | 5 | 4.07 | 0.83 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 7, recommendation (%), 1 | 1 | 6.55 | 4.33 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 8, ET (%), NA | 1 | 0 | 0.5 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 9, ET (%), NA | 4 | 1.4 | 2.32 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 9, recommendation (%), 1 | 67 | 74.9 | 7.22 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 9, duration (weeks), NA | 77 | 79.11 | 2.11 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 10, duration (weeks), NA | 76 | 78.94 | 2.16 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 12, allocation, 1 | 6 | 8.71 | 1.39 |
| reproduce_Takeda2020.R | TITE-BOIN-ET, Scenario 12, duration (weeks), NA | 14 | 20.72 | 2.61 |
| reproduce_Takeda2020.R | BOIN-ET, Scenario 2, allocation, 2 | 5 | 3.76 | 0.96 |
| reproduce_Takeda2020.R | BOIN-ET, Scenario 4, allocation, 2 | 5 | 3.94 | 0.94 |
| reproduce_Takeda2020.R | BOIN-ET, Scenario 5, allocation, 1 | 4 | 3.21 | 0.67 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 4 doses, PCS | 49.1 | 53.53 | 1.43 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 4 doses, PCA | 33.5 | 32.37 | 0.45 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 4 doses, PTS | 0.1 | 8.79 | 0.85 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 4 doses, PTA | 1 | 17.08 | 0.63 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 4 doses, N | 25.4 | 31.7 | 0.32 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 4 doses, Dur | 12.6 | 14.36 | 0.15 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 4 doses, PCS | 46.4 | 50.74 | 1.4 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 4 doses, PCA | 29 | 31.12 | 0.49 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 4 doses, PTS | 0.1 | 8.16 | 0.82 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 4 doses, PTA | 2.9 | 18.7 | 0.68 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 4 doses, N | 25.1 | 27.86 | 0.29 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 4 doses, Dur | 9.5 | 10.98 | 0.13 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 4 doses, PCS | 48.4 | 52.86 | 1.42 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 4 doses, PCA | 33.5 | 32.29 | 0.45 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 4 doses, PTS | 0.1 | 8.18 | 0.82 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 4 doses, PTA | 1 | 17.03 | 0.63 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 4 doses, N | 25.4 | 31.64 | 0.32 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 4 doses, Dur | 13.5 | 15.22 | 0.15 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 4 doses, PCS | 46 | 49.42 | 1.39 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 4 doses, PCA | 29.1 | 31.17 | 0.5 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 4 doses, PTS | 0.1 | 7.34 | 0.79 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 4 doses, PTA | 2.9 | 18.89 | 0.67 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 4 doses, N | 25.1 | 27.75 | 0.29 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 4 doses, Dur | 10.4 | 11.81 | 0.13 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 4 doses, PCS | 47.6 | 51.06 | 1.4 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 4 doses, PCA | 30.4 | 31.17 | 0.5 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 4 doses, PTS | 0.5 | 8.09 | 0.82 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 4 doses, PTA | 4.2 | 19.03 | 0.68 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 4 doses, Dur | 9.9 | 10.78 | 0.13 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 4 doses, PCA | 30.2 | 30.88 | 0.5 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 4 doses, PTS | 0.5 | 7.53 | 0.8 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 4 doses, PTA | 4.3 | 19.11 | 0.68 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 4 doses, Dur | 10.8 | 11.61 | 0.13 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 5 doses, PCS | 41.4 | 45.86 | 1.27 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 5 doses, PCA | 27.1 | 26.24 | 0.36 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 5 doses, PTS | 0.5 | 7.54 | 0.72 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 5 doses, PTA | 1.5 | 14.66 | 0.51 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 5 doses, N | 28.7 | 36.36 | 0.34 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 5 doses, Dur | 13.7 | 15.94 | 0.14 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 5 doses, PCS | 40.5 | 44.34 | 1.26 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 5 doses, PCA | 24.3 | 25.16 | 0.38 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 5 doses, PTS | 0.1 | 7.07 | 0.7 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 5 doses, PTA | 2.6 | 15.56 | 0.54 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 5 doses, N | 28.9 | 32.98 | 0.34 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 5 doses, Dur | 11 | 12.77 | 0.15 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 5 doses, PCS | 41.5 | 46.01 | 1.27 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 5 doses, PCA | 27.1 | 26.23 | 0.36 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 5 doses, PTS | 0.6 | 7.14 | 0.7 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 5 doses, PTA | 1.5 | 14.63 | 0.51 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 5 doses, N | 28.6 | 36.47 | 0.34 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 5 doses, Dur | 14.6 | 16.84 | 0.14 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 5 doses, PCS | 40 | 43.47 | 1.25 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 5 doses, PCA | 24.4 | 25.12 | 0.38 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 5 doses, PTS | 0.1 | 6.65 | 0.68 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 5 doses, PTA | 2.6 | 15.61 | 0.54 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 5 doses, N | 29 | 32.95 | 0.34 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 5 doses, Dur | 11.9 | 13.65 | 0.15 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 5 doses, PCS | 40.1 | 43.97 | 1.25 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 5 doses, PTS | 0.5 | 7.09 | 0.7 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 5 doses, PTA | 3.1 | 15.64 | 0.54 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 5 doses, N | 29.3 | 32.98 | 0.34 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 5 doses, Dur | 10.6 | 12.61 | 0.15 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 5 doses, PCS | 40.6 | 43.53 | 1.24 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 5 doses, PTS | 0.4 | 6.74 | 0.68 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 5 doses, PTA | 3.2 | 15.77 | 0.54 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 5 doses, N | 29.4 | 32.95 | 0.35 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 5 doses, Dur | 11.4 | 13.52 | 0.15 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 6 doses, PCS | 35.4 | 40.52 | 1.14 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 6 doses, PTS | 0.7 | 6.37 | 0.61 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 6 doses, PTA | 1.4 | 12.04 | 0.42 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 6 doses, N | 31.2 | 41.01 | 0.38 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-C, 6 doses, Dur | 14.7 | 17.5 | 0.15 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 6 doses, PCS | 35.8 | 39.42 | 1.13 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 6 doses, PTS | 0.1 | 6.14 | 0.6 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 6 doses, PTA | 1.9 | 12.23 | 0.43 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 6 doses, N | 33.3 | 38.81 | 0.4 |
| reproduce_Takeda2025.R | Table 3 (30 days), BF-BOIN-ET-A, 6 doses, Dur | 12.4 | 14.79 | 0.17 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 6 doses, PCS | 35.2 | 40.55 | 1.14 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 6 doses, PCA | 22.2 | 21.72 | 0.29 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 6 doses, PTS | 0.7 | 5.98 | 0.6 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 6 doses, PTA | 1.4 | 11.85 | 0.42 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 6 doses, N | 31.1 | 41.04 | 0.38 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-C, 6 doses, Dur | 15.5 | 18.41 | 0.15 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 6 doses, PCS | 35.5 | 39.02 | 1.12 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 6 doses, PTS | 0.2 | 5.7 | 0.58 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 6 doses, PTA | 1.9 | 12.1 | 0.43 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 6 doses, N | 33.4 | 38.78 | 0.4 |
| reproduce_Takeda2025.R | Table 3 (60 days), BF-BOIN-ET-A, 6 doses, Dur | 13.4 | 15.68 | 0.17 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 6 doses, PCS | 35.3 | 39.65 | 1.13 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 6 doses, PCA | 21.1 | 20.68 | 0.29 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 6 doses, PTS | 0.5 | 6.19 | 0.61 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 6 doses, PTA | 2.5 | 12.21 | 0.43 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 6 doses, N | 32.2 | 38.94 | 0.4 |
| reproduce_Takeda2025.R | Table S8 (30 days), BF-BOIN-ET-A, 6 doses, Dur | 11.6 | 14.67 | 0.17 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 6 doses, PCS | 36 | 39.28 | 1.13 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 6 doses, PTS | 0.4 | 6.02 | 0.6 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 6 doses, PTA | 2.5 | 12.27 | 0.43 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 6 doses, N | 31.8 | 39.02 | 0.4 |
| reproduce_Takeda2025.R | Table S8 (60 days), BF-BOIN-ET-A, 6 doses, Dur | 12.4 | 15.63 | 0.17 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 2, Selection (%) DL2 | 9 | 12.27 | 2.807 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 3, Patients DL3 | 6.6 | 5.962 | 0.606 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 5, Patients DL6 | 2.4 | 2.009 | 0.342 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 6, Patients DL1 | 17.7 | 20.599 | 0.787 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 7, Patients DL1 | 18.7 | 20.075 | 0.887 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 8, Patients DL5 | 1.3 | 0.815 | 0.244 |
| reproduce_Takeda2022.R | gBOIN-ET, Scenario 8, Patients DL6 | 0.2 | 0.06 | 0.091 |
| reproduce_Zhou2022.R | Zhou 2022 Figure 3, Scenario 7, TITE-BOIN12AL, n_pts_obd | 14.3 | 15.44 | 0.94 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 3, sel_overtox, wT = 0.05 | 6.54 | 4.66 | 1.53 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 4, sel_overtox, wT = 0.11 | 23.64 | 20.22 | 2.6 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, sel_overtox, Comb-BOIN12 (AT=1, AE=2) | 23.64 | 20.22 | 2.6 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, sel_overtox, Comb-BOIN12 (AT=2, AE=3) | 23.64 | 20.22 | 2.6 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 4, sel_overtox, wT = 0.05 | 26.02 | 22.10 | 2.68 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 4, sel_overtox, wT = 0.17 | 21.48 | 18.92 | 2.51 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 7, sel_overtox, wT = 0.11 | 23.56 | 20.06 | 2.6 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 7, sel_overtox, Comb-BOIN12 (AT=1, AE=2) | 23.56 | 20.06 | 2.6 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 7, sel_overtox, Comb-BOIN12 (AT=2, AE=3) | 23.56 | 20.06 | 2.6 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 7, sel_overtox, wT = 0.05 | 26.06 | 20.44 | 2.68 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 7, sel_overtox, wT = 0.17 | 22.4 | 18.74 | 2.55 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 13, sel_obdc, wT = 0.17 | 79.6 | 76.90 | 2.47 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 14, sel_obdc, wT = 0.11 | 42.76 | 37.08 | 3.02 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 14, sel_obdc, Comb-BOIN12 (AT=1, AE=2) | 42.76 | 37.08 | 3.02 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 14, sel_obdc, Comb-BOIN12 (AT=2, AE=3) | 42.76 | 37.08 | 3.02 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 14, sel_obdc, wT = 0.05 | 43.4 | 37.52 | 3.02 |
| reproduce_Lu2025.R | Lu 2025 SI Figure S2, Scenario 14, sel_obdc, wT = 0.17 | 41.74 | 35.88 | 3.01 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 1, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 46.16 | 50.48 | 3.05 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, sel_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 28.11 | 32.96 | 2.87 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, pts_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 17.81 | 19.35 | 1.44 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, sel_overtox, TITE-Comb-BOIN12 (AT=1, AE=2) | 28.12 | 22.36 | 2.75 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 28.74 | 34.08 | 2.89 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 4, sel_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 29.72 | 23.30 | 2.79 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 5, sel_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 37.86 | 43.94 | 3.03 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 5, pts_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 30.33 | 32.24 | 1.52 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 5, sel_overtox, TITE-Comb-BOIN12 (AT=1, AE=2) | 45.12 | 39.24 | 3.04 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 5, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 37.1 | 43.18 | 3.02 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 5, sel_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 45.36 | 40.76 | 3.04 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 7, sel_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 20.42 | 24.86 | 2.64 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 7, sel_overtox, TITE-Comb-BOIN12 (AT=1, AE=2) | 27.76 | 21.20 | 2.74 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 7, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 20.84 | 25.08 | 2.65 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 7, sel_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 28.18 | 21.82 | 2.75 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 8, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 27.02 | 30.74 | 2.82 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 8, pts_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 13.47 | 15.17 | 1.55 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 12, pts_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 21.76 | 20.63 | 1.13 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 13, pts_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 52.91 | 58.40 | 2.5 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 13, pts_overtox, TITE-Comb-BOIN12 (AT=1, AE=2) | 18.14 | 15.05 | 1.36 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 13, pts_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 53.27 | 59.44 | 2.52 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 13, pts_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 17.54 | 14.89 | 1.37 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 14, pts_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 16.14 | 17.50 | 1.25 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 14, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 41.62 | 37.02 | 3.01 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 14, pts_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 15.83 | 17.48 | 1.27 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 15, pts_overtox, TITE-Comb-BOIN12 (AT=1, AE=2) | 21.73 | 19.90 | 1.14 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 15, sel_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 6.22 | 4.56 | 1.5 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 15, pts_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 20.91 | 19.73 | 1.15 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 16, sel_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 24.28 | 21.54 | 2.62 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 16, pts_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 20.4 | 22.07 | 1.28 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 17, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 28.78 | 31.94 | 2.85 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 17, pts_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 22.21 | 23.53 | 1.24 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 17, sel_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 53.2 | 49.90 | 3.04 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 17, pts_overtox, TITE-Comb-BOIN12 (AT=2, AE=3) | 34.96 | 36.95 | 1.42 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 18, pts_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 30.0 | 32.63 | 1.5 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 18, pts_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 30.43 | 33.13 | 1.53 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 19, pts_obdc, TITE-Comb-BOIN12 (AT=1, AE=2) | 35.27 | 37.48 | 1.58 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 19, sel_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 61.8 | 64.92 | 2.91 |
| reproduce_Lu2025.R | Lu 2025 Figure 2, Scenario 19, pts_obdc, TITE-Comb-BOIN12 (AT=2, AE=3) | 34.88 | 37.54 | 1.58 |

## References

Chen, Y., Zhou, H., Nakajima, K. and He, P. (2026). BOIN Designs for
Dose Escalation With Selected Dose Combinations in Oncology Phase I
Trials. arXiv:2605.04212.

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. *Journal of the American Statistical
Association*, 120(552), 2646-2657.

Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
Bayesian optimal interval design considering efficacy and toxicity to
identify the optimal dose combinations. *Statistical Methods in Medical
Research*, 33(4), 716-727.

Kojima, M., Wende, W. and Zhao, H. (2024). Tips for Accelerating BOIN
Design. *Therapeutic Innovation & Regulatory Science*, 58, 1129-1137.

Kojima, M. and Takeda, K. (2026). Multi-Armed Bandits Backfill Bayesian
Optimal Interval Design. *Journal of Biopharmaceutical Statistics*,
36(6), 1699-1712.

Lin, R. and Yin, G. (2017). Bayesian Optimal Interval Design for Dose
Finding in Drug-Combination Trials. *Statistical Methods in Medical
Research*, 26(5), 2155-2167.

Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
optimal interval phase I/II trial design for utility-based dose finding
in immunotherapy and targeted therapies. *JCO Precision Oncology*, 4,
1393-1402.

Liu, S. and Yuan, Y. (2015). Bayesian optimal interval designs for phase
I clinical trials. *Journal of the Royal Statistical Society: Series C*,
64, 507-523.

Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
utility-based Bayesian optimal interval design for dose optimization in
cancer drug-combination trials. *Statistics in Biopharmaceutical
Research*, 17(2), 266-276.

Mu, R., Yuan, Y., Xu, J., Mandrekar, S. J. and Yin, J. (2019). gBOIN: a
unified model-assisted phase I trial design accounting for toxicity
grades, and binary or continuous end points. *Journal of the Royal
Statistical Society: Series C*, 68, 289-308.

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. *Pharmaceutical Statistics*, 24(2), e2444.

Sweeting, M., Slade, D., Jackson, D. and Brock, K. (2025). Potential
outcome simulation for efficient head-to-head comparison of adaptive
dose-finding designs. *Biometrics*, 81(1), ujaf012.

Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian optimal
interval design for dose finding based on both efficacy and toxicity
outcomes. *Pharmaceutical Statistics*, 17(4), 383-395.

Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET:
Time-to-event Bayesian optimal interval design to accelerate
dose-finding based on both efficacy and toxicity outcomes.
*Pharmaceutical Statistics*, 19(3), 335-349.

Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
Bayesian optimal interval design for optimal dose-finding accounting for
ordinal graded efficacy and toxicity in early clinical trials.
*Biometrical Journal*, 64(7), 1178-1191.

Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
design to accelerate dose-finding accounting for ordinal graded efficacy
and toxicity outcomes. *Biometrical Journal*, 65(7), 2200265.

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. *Pharmaceutical Statistics*, 24(2), e2470.

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
two-stage phase I/II trial design with backfill and joint monitoring for
dose optimization. *Pharmaceutical Statistics*, 25, e70092.

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. *Statistical Methods in Medical
Research*, 35(12), 2597-2614. <doi:10.1177/09622802261488216>.

Zhang, L. and Yuan, Y. (2016). A Practical Bayesian Design to Identify
the Maximum Tolerated Dose Contour for Drug Combination Trials.
*Statistics in Medicine*, 35(27), 4924-4936.

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
information to improve dose optimization design with toxicity and
efficacy endpoints: iBOIN-ET. *Pharmaceutical Statistics*, 22(3),
440-460.

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A seamless
two-stage dose optimization design integrating backfill and adaptive
randomization. *Clinical Trials*, 22(4), 393-404.
<doi:10.1177/17407745251350596>.

Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
patients in phase I dose-escalation trials using Bayesian optimal
interval design (BOIN). *Clinical Cancer Research*, 30(4), 673-679.

Zhou, Y., Lee, J. J. and Yuan, Y. (2019). A utility-based Bayesian
optimal interval (U-BOIN) phase I/II design to identify the optimal
biological dose for targeted and immune therapies. *Statistics in
Medicine*, 38(28), S5299-S5316.

Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
Incorporating historical information to improve phase I clinical trials.
*Pharmaceutical Statistics*, 20, 1017-1034.

Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
(2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
optimal biological dose with late-onset toxicity and efficacy.
*Statistics in Medicine*, 41(11), 1918-1931.
