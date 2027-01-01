## Designs at a glance

| Design | Selects | One scenario | Several scenarios | Decision table, next dose | Selection at the end |
|----|----|----|----|----|----|
| BOIN | MTD | [`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md) | [`sim_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md) | [`boin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md), [`boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md) | [`boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md) |
| Accelerated BOIN | MTD | `sim_boin(titration = TRUE, titration_doses = 2, n_earlystop = 6)` | [`sim_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md) | [`boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md) | [`boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md) |
| iBOIN | MTD, with prior information | [`sim_iboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin.md) | [`sim_iboin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_multi.md) | [`iboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md) | [`iboin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_select_mtd.md) |
| gBOIN | MTD, from toxicity grades | [`sim_gboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin.md) | [`sim_gboin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_multi.md) | [`gboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md) | [`gboin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_select_mtd.md) |
| PoP | MTD, by a predictive Bayes factor | [`sim_pop()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md) | [`sim_pop_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop_multi.md) | [`pop_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md), [`pop_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md) | [`boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md) |
| TITE-BOIN | MTD, late-onset toxicity | [`sim_tite_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin.md) | [`sim_tite_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_multi.md) | [`tite_boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md) | [`boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md) |
| BF-BOIN, BE-BOIN | MTD, with backfilling | [`sim_bf_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md), [`sim_be_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin.md) | [`sim_bf_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_multi.md), [`sim_be_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin_multi.md) | [`bf_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md), [`be_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_next.md) |  |
| BARD | OBD of two doses compared after BF-BOIN | [`sim_bard()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md) | [`sim_bard_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md) | [`bf_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md), [`bard_randomize()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md) | [`bard_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md) |
| BOIN drug combination | MTD combination | [`sim_comb_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md) | [`sim_comb_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin_multi.md) | [`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md) | [`comb_boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_select_mtd.md) |
| BOIN-CS, BOIN-CE | MTD among selected combinations | `sim_comb_boin(dose_set = , explore_deescalation = )` | [`sim_comb_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin_multi.md) | [`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md) | [`comb_boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_select_mtd.md) |
| Waterfall | MTD contour | [`sim_waterfall()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md) | [`sim_waterfall_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall_multi.md) | [`waterfall_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_next.md) | [`waterfall_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_select_mtd.md) |
| BOIN-ET, TITE-BOIN-ET, BF-BOIN-ET | OBD | [`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md), [`sim_tite_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md), [`sim_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md) | [`sim_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md), [`sim_tite_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et_multi.md), [`sim_bf_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et_multi.md) | [`boin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md), [`boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md), [`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md), [`tite_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md), [`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md) | [`boin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md) |
| MAB-BOIN | OBD, with backfilling by a multi-armed bandit | [`sim_mab_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md) | [`sim_mab_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin_multi.md) | [`mab_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md) |  |
| iBOIN-ET | OBD, with prior information | [`sim_iboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md) | [`sim_iboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et_multi.md) | [`iboin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md) | [`boin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md) |
| BF-BOIN-ET with a second stage | OBD of two doses compared in stage 2 | [`sim_two_stage_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md) | [`sim_two_stage_bf_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et_multi.md) | [`two_stage_bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md), [`two_stage_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md) |  |
| gBOIN-ET, TITE-gBOIN-ET | OBD, from toxicity and efficacy grades | [`sim_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md), [`sim_tite_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md) | [`sim_gboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et_multi.md), [`sim_tite_gboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et_multi.md) | [`gboin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md), [`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md), [`gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md), [`tite_gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md) | [`gboin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_select_obd.md) |
| BOIN12, TITE-BOIN12 | OBD, by a utility | [`sim_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md), [`sim_tite_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12.md) | [`sim_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12_multi.md), [`sim_tite_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12_multi.md) | [`boin12_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md), [`tite_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_next.md) | [`boin12_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_select_obd.md) |
| PKBOIN-12, TITE-PKBOIN-12 | OBD, by a utility and the exposure | [`sim_pkboin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md), [`sim_tite_pkboin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md) | [`sim_pkboin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12_multi.md), [`sim_tite_pkboin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12_multi.md) | [`pkboin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_next.md), [`tite_pkboin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_next.md) | [`pkboin12_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_select_obd.md) |
| U-BOIN | OBD, by the utility of the joint outcome | [`sim_uboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin.md) | [`sim_uboin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin_multi.md) | [`uboin_utility_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_utility_table.md) | [`uboin_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_select_obd.md) |
| Comb-BOIN12, TITE-Comb-BOIN12 | OBD combination | [`sim_comb_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12.md), [`sim_tite_comb_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12.md) | [`sim_comb_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12_multi.md), [`sim_tite_comb_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12_multi.md) | [`comb_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_next.md), [`tite_comb_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_next.md) | [`comb_boin12_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_select_obd.md) |
| BOIN-ETC | Optimal dose combination | [`sim_boin_etc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md) | [`sim_boin_etc_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc_multi.md) | [`boin_etc_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_next.md) | [`boin_etc_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_select_obd.md) |
| BOIN-MC | OBD of a drug alone, then with a second drug | [`sim_boin_mc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md) | [`sim_boin_mc_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md) | [`boin_mc_next_subtrial()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md), [`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md) | [`boin_mc_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md) |
| 3+3 | MTD | [`oc_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md) (closed form), [`sim_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_3p3.md) |  | [`decision_table_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/decision_table_3p3.md) |  |

Every simulation function has an engine that returns the trials
themselves, named after the design:
[`boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md),
`tite_boin_simulate()`, `comb_boin_simulate()`, `boin_et_simulate()` and
so on. `keep_trials = TRUE` keeps them in the result of a `sim_*()`
function.

## Decision rules of the BOIN design

\\\lambda_e =
\dfrac{\log\\(1-\phi_1)/(1-\phi)\\}{\log\\\phi(1-\phi_1)/\[\phi_1(1-\phi)\]\\},
\quad \lambda_d =
\dfrac{\log\\(1-\phi)/(1-\phi_2)\\}{\log\\\phi_2(1-\phi)/\[\phi(1-\phi_2)\]\\}\\

\\\phi\\ is `target`; \\\phi_1\\ and \\\phi_2\\ are `p_saf` and `p_tox`,
\\0.6\phi\\ and \\1.4\phi\\ by default
([`boin_lambda()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_lambda.md)).
With \\\hat p\\ the observed DLT rate at the current dose:

**E**escalate if \\\hat p \le \lambda_e\\

**S**stay otherwise

**D**de-escalate if \\\hat p \ge \lambda_d\\

**DE**de-escalate and eliminate this dose and above

A dose is eliminated when \\\Pr(p \> \phi \mid \text{data}) \> 0.95\\
(`cutoff_eli`) under a uniform prior, from three patients on. At the
end, the MTD is the dose whose isotonic estimate of the DLT rate is
closest to \\\phi\\.

``` r
library(simFastBOIN)

boin_boundary(target = 0.30, max_n = 18)

decisions <- boin_decision_table(target = 0.30, max_n = 12)
print(decisions, cohort_size = 3)
plot(decisions)                       # needs ggplot2
```

![Decision table of the BOIN design with a target DLT rate of 0.30: one
colored cell per number of patients and number of DLTs, with the letters
E, S, D and DE.](figures/decision.png)

`plot(decisions)`: the decision for every number of patients treated
(columns) and of DLTs (rows).

## Simulate one scenario

``` r
oc <- sim_boin(target = 0.30, p_true = c(0.05, 0.15, 0.30, 0.45, 0.60),
               n_cohort = 10, cohort_size = 3, n_trials = 10000,
               seed = 123)
oc
oc$sel_percent      # trials selecting each dose as the MTD (%)
oc$n_pts_dose       # average number of patients at each dose
oc$percent_no_mtd   # trials ending without an MTD (%)
```

The result prints the true DLT rates, the selection and the average
numbers of patients and DLTs at each dose, and the use of the doses
above the target. With `keep_trials = TRUE` it also holds the trials. A
seed gives the same trials as `BOIN::get.oc()` with the same arguments;
set `n_earlystop` explicitly when comparing, since its default is 18
here and 100 in 'BOIN'.

``` r
sim_boin_multi(
  target = 0.30,
  scenarios = list("MTD at dose 2" = c(0.15, 0.30, 0.45, 0.60, 0.75),
                   "MTD at dose 4" = c(0.02, 0.06, 0.15, 0.30, 0.50)),
  n_cohort = 10, cohort_size = 3, n_trials = 10000, seed = 123
)
```

## Common arguments

|  |  |
|----|----|
| `target` | Target DLT rate; `target_resp` the response rate of the designs for the OBD, a target for BOIN-ET and the lowest acceptable rate for BOIN12 and BF-BOIN-ET |
| `p_true` | True DLT rates: a vector of the doses, or a matrix for two drugs, with the levels of drug A in the rows; `p_resp` the true response rates |
| `n_cohort`, `cohort_size` | Number of cohorts and patients per cohort |
| `n_trials`, `seed` | Number of simulated trials (10,000) and the seed (123) |
| `start_dose` | Dose of the first cohort (1, or `c(1, 1)` for two drugs) |
| `n_earlystop` | Stop once this many patients are at the current dose and the design would stay |
| `cutoff_eli` | Posterior probability that eliminates a dose (0.95) |
| `extrasafe`, `offset` | Stricter stopping rule at the lowest dose |
| `titration` | One patient per dose until the first DLT; `titration_doses` ends it at a dose |
| `window`, `accrual_rate` | Assessment window and patients per unit of time, for the designs with time |
| `keep_trials` | Keep the simulated trials in the result |
| `paired` | Treat the same simulated patients in all designs with the same seed, for `oc_difference()` |
| `boin_compatible`, `boinet_compatible` | The rules of 'BOIN' (waterfall) and of 'boinet' (BOIN-ET, TITE-BOIN-ET, gBOIN-ET and TITE-gBOIN-ET) where they differ from those of the package |

The arguments of a design are those of its help page; the `_multi()`
versions take `scenarios` in place of the true rates.

## Prior information, toxicity grades and PoP

**iBOIN** moves the boundaries of every dose by a skeleton, a prior DLT
rate for every dose, worth `prior_ess` patients.

``` r
skeleton <- c(0.10, 0.19, 0.30, 0.42, 0.54)
bd <- iboin_boundary(target = 0.30, skeleton = skeleton, prior_ess = 3,
                     max_n = 9)
bd
plot(bd)                              # the decisions at every dose
sim_iboin(target = 0.30, p_true = c(0.08, 0.15, 0.31, 0.45, 0.55),
          skeleton = skeleton, prior_ess = 3, n_cohort = 10,
          cohort_size = 3, n_earlystop = 100, n_trials = 2000, seed = 123)
```

`robust = TRUE` gives the robust prior; `select_with_prior = FALSE`
selects the MTD from the data alone.

**gBOIN** decides from the toxicity grades, by the normalized score of
each patient; the probabilities of the grades are a matrix with one row
per grade and one column per dose.

``` r
p_grade <- rbind(
  "Grade 0-1" = c(0.83, 0.75, 0.62, 0.51, 0.34, 0.19),
  "Grade 2"   = c(0.12, 0.15, 0.18, 0.19, 0.16, 0.11),
  "Grade 3"   = c(0.04, 0.07, 0.11, 0.14, 0.15, 0.11),
  "Grade 4"   = c(0.01, 0.03, 0.09, 0.16, 0.35, 0.59)
)
gbd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
                      max_n = 18)
print(gbd, cohort_size = 3)           # boundaries of the total score
plot(gbd, cohort_size = 3)
sim_gboin(target = 0.47 / 1.5, p_grade = p_grade,
          score = c(0, 0.5, 1, 1.5), n_cohort = 10, cohort_size = 3,
          n_earlystop = 100, n_trials = 2000, seed = 123)
```

The target is on the scale of the score divided by its maximum: a target
of 0.47 for scores up to 1.5 is `0.47 / 1.5`. `elim_rule = "count"`
eliminates doses with the rule of 'UnifiedDoseFinding'.

**PoP** decides from a predictive Bayes factor, which also excludes
doses far below the target. The interval in which a dose is repeated
becomes narrower as patients are treated there.

``` r
pop <- pop_decision_table(target = 0.25, max_n = 12)
print(pop, cohort_size = 3)
plot(pop)

sim_pop(target = 0.25, p_true = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
        n_cohort = 12, cohort_size = 3, n_trials = 2000, seed = 123)
```

## Late-onset toxicity and backfilling

**TITE-BOIN** treats new patients while earlier ones are still followed.
The decisions also depend on the follow-up of the pending patients, by
the single mean imputation (`method = "imputation"`) or the effective
sample size (`method = "ess"`).

``` r
tite <- tite_boin_decision_table(target = 0.30, max_n = 15)
print(tite, cohort_size = 3)

sim_tite_boin(target = 0.30, p_true = c(0.05, 0.15, 0.30, 0.45, 0.60),
              n_cohort = 10, cohort_size = 3,
              window = 3,          # a three month assessment window
              accrual_rate = 2,    # two patients a month
              n_trials = 10000, seed = 123)
```

**BF-BOIN** backfills the patients who arrive while the escalation waits
to lower doses that are safe and have shown a response; **BE-BOIN** does
so around the time-to-event design, with the same arguments in
`sim_be_boin()`.

``` r
sim_bf_boin(target = 0.25, p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
            p_resp = c(0.10, 0.20, 0.30, 0.45, 0.58),
            n_cohort = 10, cohort_size = 3, window = 1,
            accrual_rate = 3, n_earlystop = 9, n_trials = 10000,
            seed = 123)
```

**BARD** goes on after BF-BOIN with a second stage at the MTD and the
dose below it, balanced by minimization, and selects the OBD.

``` r
sim_bard(target = 0.25, p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
         p_resp = c(0.10, 0.20, 0.30, 0.45, 0.58),
         n_cohort = 10, cohort_size = 3, window = 1,
         accrual_rate = 3, n_earlystop = 9, n_trials = 500,
         seed = 123)
```

The results of the designs with time also give the duration of the
trials.

## Combinations of two drugs

The true DLT rates are a matrix, with the levels of drug A in the rows
and those of drug B in the columns.

``` r
p_ab <- matrix(c(0.02, 0.04, 0.08, 0.14,
                 0.08, 0.25, 0.42, 0.48,
                 0.25, 0.45, 0.50, 0.60), nrow = 3, byrow = TRUE)
sim_comb_boin(target = 0.25, p_true = p_ab, n_cohort = 16,
              cohort_size = 3, n_trials = 2000, seed = 123)

# The combination for the next cohort of a trial in progress
n_pts <- matrix(c(6, 6, 0, 0,
                  3, 3, 0, 0,
                  0, 0, 0, 0), nrow = 3, byrow = TRUE)
n_tox <- matrix(c(0, 1, 0, 0,
                  1, 2, 0, 0,
                  0, 0, 0, 0), nrow = 3, byrow = TRUE)
nxt <- comb_boin_next(target = 0.25, n_pts = n_pts, n_tox = n_tox,
                      current = c(2, 2))
nxt
plot(nxt)
```

![Matrix of three levels of drug A by four of drug B with the number of
DLTs and of patients in every cell, the current combination A2B2 and the
combination for the next cohort, A1B2, marked.](figures/comb_next.png)

`plot(nxt)`: DLTs and patients at every combination, the current one,
the next one and those eliminated.

**BOIN-CS** runs the design on the combinations that `dose_set` selects;
`explore_deescalation = TRUE` gives **BOIN-CE**, which de-escalates to
an untried combination where it can.

``` r
p_cs <- matrix(c(0.05, 0.10,   NA,   NA,
                   NA, 0.12, 0.20,   NA,
                   NA,   NA, 0.22, 0.30), nrow = 3, byrow = TRUE)
sim_comb_boin(target = 0.30, p_true = p_cs, dose_set = !is.na(p_cs),
              n_cohort = 15, cohort_size = 3, n_earlystop = 9,
              n_trials = 2000, seed = 123)
```

The **waterfall** design finds the MTD contour, one combination at every
level of drug A.

``` r
p_wf <- matrix(c(0.01, 0.04, 0.11, 0.15, 0.30,
                 0.03, 0.05, 0.13, 0.30, 0.50,
                 0.07, 0.10, 0.30, 0.48, 0.54), nrow = 3, byrow = TRUE)
sim_waterfall(target = 0.30, p_true = p_wf, cohort_size = 3,
              n_trials = 2000, seed = 123)
```

`boin_compatible = TRUE` follows `BOIN::get.oc.comb(mtd.contour = TRUE)`
trial by trial. Comb-BOIN12 and BOIN-ETC look for the optimal dose
combination with `p_resp` as a matrix.

**BOIN-MC** finds the optimal dose of drug A alone, the first column of
the matrices, and then, in the same trial, together with drug B.

``` r
p_tox <- cbind(B0 = c(0.01, 0.04, 0.11, 0.15, 0.30),
               B1 = c(0.05, 0.10, 0.15, 0.30, 0.45),
               B2 = c(0.07, 0.13, 0.30, 0.45, 0.55))
p_eff <- cbind(B0 = c(0.10, 0.20, 0.30, 0.40, 0.60),
               B1 = c(0.20, 0.30, 0.40, 0.60, 0.65),
               B2 = c(0.30, 0.40, 0.60, 0.65, 0.70))
sim_boin_mc(target = 0.30, target_resp = 0.25, p_true = p_tox,
            p_resp = p_eff, n_cohort = 10, cohort_size = 3,
            window = 1, resp_window = 2, accrual_rate = 2,
            n_trials = 200, seed = 1)
```

## Optimal biological dose

The designs for the OBD also take the true response rates, `p_resp`, and
select the dose that balances the response against the toxicity.

``` r
# Decision tables for the protocol
plot(boin_et_decision_table(target = 0.30, target_resp = 0.60,
                            n = c(3, 6)))
plot(boin12_decision_table(target = 0.35, target_resp = 0.25))
plot(uboin_utility_table(3, tox_upper = 0.30, resp_lower = 0.20))

# BOIN-ET: Scenario 1 of Takeda et al. (2018)
sim_boin_et(target = 0.30, target_resp = 0.60,
            p_true = c(0.05, 0.15, 0.25, 0.30, 0.35, 0.40),
            p_resp = c(0.05, 0.35, 0.55, 0.65, 0.75, 0.70),
            n_cohort = 12, cohort_size = 3, n_trials = 2000, seed = 123)

# BOIN12: Scenario 1 of Lin et al. (2020)
sim_boin12(target = 0.35, target_resp = 0.25,
           p_true = c(0.05, 0.12, 0.27, 0.35, 0.50),
           p_resp = c(0.20, 0.35, 0.36, 0.37, 0.38),
           n_cohort = 12, cohort_size = 3, n_trials = 2000, seed = 123)

# U-BOIN: the utility of the joint outcome of a patient
sim_uboin(tox_upper = 0.30, resp_lower = 0.20,
          p_true = c(0.02, 0.15, 0.30, 0.45, 0.60),
          p_resp = c(0.20, 0.65, 0.65, 0.65, 0.65),
          n_cohort = 18, cohort_size = 3, resp_assoc = 0.2,
          n_trials = 2000, seed = 123)
```

|  |  |
|----|----|
| `est_method`, `obd_method` | Estimates of the rates and selection of the OBD of BOIN-ET (the rules of 'boinet') |
| `psi00`, `psi11` | Utility of no DLT and no response, and of a DLT with a response (40 and 60) |
| `utility` | Utilities of the four joint outcomes of U-BOIN |
| `p_grade`, `p_resp_grade` | Probabilities of the grades of toxicity and efficacy of gBOIN-ET |

## Optimal biological dose with prior information, PK, bandits or a second stage

**iBOIN-ET** brings a skeleton of DLT rates and one of response rates
into the boundaries of BOIN-ET; **PKBOIN-12** adds the exposure of the
patients to BOIN12.

``` r
# iBOIN-ET: Scenario 1 of Zhao, Liu and Takeda (2023)
sim_iboin_et(target = 0.30, target_resp = 0.50,
             p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
             p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70),
             skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
             skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
             prior_ess = 5, n_cohort = 10, cohort_size = 3,
             cutoff_eli_resp = 0.99, n_trials = 1000, seed = 123)

# PKBOIN-12: Scenario 5 of Sun and Tu (2025)
sim_pkboin12(target = 0.35, target_resp = 0.25,
             p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
             p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
             pk_true = c(1000, 2000, 4000, 6000, 7500, 9000),
             pk_target = 6000, n_cohort = 15, cohort_size = 3,
             n_trials = 1000, seed = 123)
```

**MAB-BOIN** backfills to the dose that a bandit algorithm chooses from
the responses so far. The **two-stage** design goes on after BF-BOIN-ET
with more patients at two doses, and stops them for futility or
efficacy.

``` r
# MAB-BOIN: Scenario 2 of Kojima and Takeda (2026)
sim_mab_boin(target = 0.30, target_resp = 0.25,
             p_true = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
             p_resp = c(0.05, 0.25, 0.50, 0.45, 0.40, 0.35),
             n_cohort = 12, cohort_size = 3, window = 30,
             resp_window = 45, accrual_rate = 1 / 10,
             algorithm = "ucb", n_trials = 300, seed = 123)

# Two stages: Scenario 4 of Takeda et al. (2026)
stage2 <- two_stage_boundary(h0 = c(0.10, 0.15, 0.30, 0.45),
                             h1 = c(0.05, 0.45, 0.15, 0.35),
                             looks = c(18, 24, 30, 36))
plot(stage2)
sim_two_stage_bf_boin_et(target = 0.30, target_resp = 0.25,
                         p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
                         p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
                         boundary = stage2, window = 1,
                         accrual_rate = 3, n_trials = 300, seed = 123)
```

|  |  |
|----|----|
| `prior_ess` | Number of patients that the skeletons are worth |
| `pk_target` | Lowest mean PK value at which the drug is expected to work |
| `algorithm` | `"epsilon_greedy"`, `"ucb"` or `"thompson"` |
| `h0`, `h1` | Probabilities of response with DLT, response alone, DLT alone and neither under the two hypotheses |
| `looks` | Numbers of patients at a dose at which its data are examined |

## Compare designs and scenarios

`oc_scenarios()` gives the true MTD (and OBD) of every scenario,
`oc_results()` sets the results of several designs side by side and
`oc_compare()` judges them against the true doses. Nothing is simulated
again.

``` r
scenarios <- list("Scenario 1" = c(0.05, 0.10, 0.20, 0.30, 0.45),
                  "Scenario 2" = c(0.10, 0.30, 0.45, 0.55, 0.65))
truth <- oc_scenarios(scenarios, target = 0.30)

design <- list(target = 0.30, scenarios = scenarios, n_cohort = 10,
               cohort_size = 3, n_trials = 1000, seed = 123)
boin <- do.call(sim_boin_multi, design)
tite <- do.call(sim_tite_boin_multi,
                c(design, list(window = 1, accrual_rate = 2)))
three <- lapply(scenarios, function(p) oc_3p3(p_true = p))

results <- oc_results(BOIN = boin, "TITE-BOIN" = tite, "3+3" = three)
plot(results)                         # selection (%) by dose

comparison <- oc_compare(BOIN = boin, "TITE-BOIN" = tite, "3+3" = three,
                         truth = truth)
comparison
plot(comparison)
```

![Bars of the percentage of trials selecting each dose, one panel per
scenario, colored by design: BOIN, TITE-BOIN and
3+3.](figures/results.png)

`plot(results)`: the selection of every dose by design and scenario;
`metric = "n_pts"` draws the patients.

![Panels of the percentage of trials selecting the true MTD, the
percentage of patients treated there, the percentage of trials selecting
an overdose and the number of patients treated at overdoses, by scenario
and design.](figures/compare.png)

`plot(comparison)`: correct selection, patients at the true MTD,
overdose selection and patients at overdoses.

`oc_difference()` gives the differences from the first design with their
Monte Carlo errors. Between similar designs they are far more precise
when the designs treat the same simulated patients, with
`paired = TRUE`.

``` r
same <- c(design, list(paired = TRUE, keep_trials = TRUE))
difference <- oc_difference(BOIN = do.call(sim_boin_multi, same),
                            PoP = do.call(sim_pop_multi, same),
                            truth = truth)
difference
plot(difference)
```

![Differences between PoP and BOIN in correct selection and in overdose
selection, one point per scenario with its 95 percent confidence
interval, beside a line at zero.](figures/difference.png)

`plot(difference)`: the difference from the first design in every
scenario, with its 95% confidence interval; pale, the interval that as
many independent trials would give.

The designs must be all for one drug or all for two drugs, with the same
doses. A design is given as the result of a `sim_*()` function, of its
`_multi()` version, or as a list of results named by the scenarios. The
waterfall design has its own summaries of the contour.

## Random scenarios

Averages over thousands of scenarios generated at random, in which every
dose is the correct one equally often. All scenarios are simulated in
one call.

``` r
random <- random_tox_scenarios(n_scenarios = 10000, n_doses = 5,
                               target = 0.30)
plot(random)
over <- list(scenarios = random, target = 0.30, n_cohort = 10,
             cohort_size = 3)
average <- oc_compare(
  BOIN  = do.call(sim_random_scenarios, c(sim_boin, over)),
  PoP   = do.call(sim_random_scenarios, c(sim_pop, over)),
  "3+3" = sim_random_scenarios(oc_3p3, random)
)
average
plot(average)

# DLT and response probabilities, for the OBD
random_tox_resp_scenarios(n_scenarios = 1000, n_doses = 5,
                          target = 0.30, target_resp = 0.25)
```

![Panels of the percentage of trials selecting the true MTD, the
percentage of patients treated there, the percentage of trials selecting
an overdose and the number of patients treated at overdoses, by the
level of the MTD and over all scenarios, for BOIN, PoP and
3+3.](figures/random.png)

`plot(average)`: averages over the scenarios with the MTD at each dose,
and over all of them.

`sim_random_scenarios()` takes the simulation function of any design;
for grades, pharmacokinetic outcomes and combinations the scenarios are
given as a list. One trial per scenario gives the most precise averages.
See [random
scenarios](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-random-scenarios.md).

## The 3+3 design

``` r
p_true <- c(0.05, 0.15, 0.25, 0.45, 0.60)
oc_3p3(p_true = p_true)                       # in closed form
oc_3p3(p_true = p_true, mtd_rule = "expand")
sim_3p3(p_true = p_true, n_trials = 10000)    # the same by simulation
decision_table_3p3()
```

`mtd_rule = "previous"` (the default) names the dose below the one
declared too toxic; `"expand"` the highest dose with at most one DLT out
of six patients.

## Conduct a trial

The next dose is read off the decision table of the design
(`boin_decision_table()`, `tite_boin_decision_table()`,
`boin_et_decision_table()`, `boin12_decision_table()`,
`uboin_utility_table()`), or given with the reason by the `*_next()`
function of the design, which takes the data of the trial. With
backfilling, it also gives the dose of a patient who arrives while the
last cohort is assessed:

``` r
patients <- data.frame(
  dose      = c(1, 1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, NA, 2, 2, 2),       # NA: backfilled
  enter     = c(0, 10, 20, 41, 51, 61, 72),  # days
  tox_time  = c(NA, NA, NA, NA, NA, 75, NA),
  resp_time = c(NA, 30, NA, 60, NA, 80, NA)
)
following <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
                             patients = patients, time = 90,
                             n_doses = 5, window = 30)
following                             # the decision with its reason
plot(following)
```

![Row of five doses with the numbers of DLTs, of responses and of
patients at each: dose 1 is marked for backfilling, dose 2 is the
current dose, doses 3 to 5 are not treated.](figures/next_dose.png)

`plot(following)`: DLTs and responses among the patients of every dose,
the current dose, the next one and the one for backfilling.

At the end, the selection functions take the numbers of patients and
DLTs of every dose, one row per trial.

``` r
n_pts <- matrix(c(3, 6, 9, 3), nrow = 1)
n_tox <- matrix(c(0, 1, 3, 2), nrow = 1)
boin_select_mtd(n_pts, n_tox, target = 0.30)
boin_isotonic(n_pts, n_tox)        # isotonic estimates of the DLT rates
```

[The next dose of a
trial](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md)
lists the table or the function of every design.

## How the package is checked

- `inst/reproduce/`: scripts that reproduce the tables and figures of
  the articles of the designs.
- `inst/validation/`: scripts that compare the package with 'BOIN',
  'boinet', 'bfboinet', 'UnifiedDoseFinding', 'PoPdesign', 'escalation'
  and the code of the authors; where the rules and the random numbers
  are the same, the results are equal.
- Every compared value is PASS, EXPLAINED (a reason was found, listed in
  `inst/validation/explained.csv`), FAIL or INFO: [How the package is
  checked](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-validation.md).
- `inst/benchmark/benchmark.R` times the package against the reference
  packages: [Computation
  time](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-speed.md).

## Install and documentation

``` r
install.packages("simFastBOIN")
# The development version
pak::pak("gosukehommaEX/simFastBOIN")

vignette("simFastBOIN-introduction", package = "simFastBOIN")
```

- Articles:
  [Introduction](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-introduction.md),
  [late-onset
  toxicity](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-tite.md),
  [backfilling](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-backfill.md),
  [drug
  combinations](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-combination.md),
  [BOIN-ET](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md),
  [BOIN12 and
  U-BOIN](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin12.md),
  [comparing designs and
  scenarios](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-comparison.md),
  [random
  scenarios](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-random-scenarios.md),
  [the next dose of a
  trial](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md).
- [Reference](https://gosukehommaex.github.io/simFastBOIN/dev/reference/index.md)
  of all functions and
  [changelog](https://gosukehommaex.github.io/simFastBOIN/dev/news/index.md).
- Source and issues:
  [github.com/gosukehommaEX/simFastBOIN](https://github.com/gosukehommaEX/simFastBOIN).

This sheet describes the development version, 2.3.0.9000. Its new
designs and functions are not in the version on CRAN.
