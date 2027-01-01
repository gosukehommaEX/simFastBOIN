# simFastBOIN

> **This is the development version of simFastBOIN (2.3.0.9000).** It is
> on the way to the next release, and new functions may still change.
> The released version is 2.3.0, on
> [CRAN](https://CRAN.R-project.org/package=simFastBOIN), with its
> documentation at <https://gosukehommaex.github.io/simFastBOIN/>. The
> documentation of the development version is at
> <https://gosukehommaex.github.io/simFastBOIN/dev/>.

Simulation tools for Bayesian optimal interval (BOIN) designs in phase I
dose-finding trials. The documentation, with the nine vignettes, is also
available at <https://gosukehommaex.github.io/simFastBOIN/>, with a
[cheat
sheet](https://gosukehommaex.github.io/simFastBOIN/cheatsheet/simFastBOIN_cheatsheet.html)
of the functions and articles on [how the package is
checked](https://gosukehommaex.github.io/simFastBOIN/articles/simFastBOIN-validation.html)
and on its [computation
time](https://gosukehommaex.github.io/simFastBOIN/articles/simFastBOIN-speed.html).

## Overview

simFastBOIN tabulates the BOIN decision boundaries, simulates the design
to obtain operating characteristics, and applies the MTD selection rule
used at the end of a trial. The simulation engine is written in C++.

The engine draws one uniform variate per patient, in enrollment order,
and applies the decision rules in the same order as
[`BOIN::get.oc()`](https://rdrr.io/pkg/BOIN/man/get.oc.html). With the
same seed and matching arguments the two implementations agree trial by
trial, not merely on average. The test suite checks this directly
against the BOIN package rather than relying on a tolerance, so the
claim is verifiable rather than asserted. A wider comparison ships with
the package as `inst/validation/compare-with-BOIN.R`, which runs 200
configurations covering every combination of the options the two
packages share, including `extrasafe` and `titration`.

Version 2.1.0 adds the time-to-event BOIN (TITE-BOIN) design, for
toxicity that appears late in the assessment window or accrual that
outpaces it. New patients are treated while earlier ones are still being
followed, with the pending outcomes handled either by the single mean
imputation of Yuan et al. (2018) or by the effective sample size of Lin
and Yuan (2020). The decision table reproduces the published tables of
Yuan et al. (2018) entry by entry, and whenever no patient is pending
the simulated trials are identical to those of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
with the same seed.

The same version adds backfilling: patients who arrive while the dose
escalation waits are treated at a lower dose that is safe and has shown
a response. BF-BOIN (Zhao et al., 2024) backfills around the BOIN
design, and BE-BOIN (Chen et al., 2026) around the time-to-event design.
The operating characteristics of Table 4 of Zhao et al. (2024) are
reproduced within simulation error.

For trials of two drugs given together, the same version adds the BOIN
drug-combination design of Lin and Yin (2017), which looks for an MTD
combination in a matrix of doses. It follows
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
trial by trial and reproduces the example of Yan et al. (2020) to the
printed precision.

Version 2.2.0 adds the BOIN-ET design of Takeda et al. (2018), which
decides from both the DLT and the response and selects the optimal
biological dose (OBD), with its time-to-event (TITE-BOIN-ET) and
backfill (BF-BOIN-ET) versions. The boundaries and the decision table of
Takeda et al. (2018) are reproduced exactly, and the operating
characteristics agree within simulation error with those of the ‘boinet’
and ‘bfboinet’ packages of the authors.

The same version adds the BOIN12 design of Lin et al. (2020), which
treats each cohort at the dose with the most desirable balance of
response and toxicity, measured by a utility. Its desirability score
table reproduces Table 3 of the article in all 166 cells, and its engine
agrees trial by trial with a separate Python implementation. The
titration of the BOIN design can now stop at a given dose, which with an
early stop at six patients gives the accelerated BOIN design of Kojima
et al. (2024).

Its time-to-event version, TITE-BOIN12 (Zhou et al., 2022), treats new
patients while the DLT or the response of earlier patients is still
pending, which shortens the trial; when every decision waits for all the
outcomes it gives exactly the trials of BOIN12.

Comb-BOIN12 (Lu et al., 2025) extends BOIN12 to two drugs given together
and selects the optimal biological dose combination with a logistic
model of the response. With one row of combinations its trials are those
of BOIN12. TITE-Comb-BOIN12 applies its rules at the decision times of
TITE-BOIN12. BOIN-ETC (Kakizume et al., 2024) divides the dose matrix of
two drugs into subtrials along which the toxicity increases, runs
BOIN-ET in each of them and selects the optimal dose combination by a
utility, in the three versions of the article.

Version 2.3.0 adds six designs. Two extend the single-agent design: the
iBOIN design of Zhou et al. (2021) brings prior information, a skeleton
of prior DLT probabilities and a prior effective sample size, into the
decision boundaries, which then depend on the dose;
[`iboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md)
reproduces Table 1 of the article, and without prior information the
trials are those of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md).
The gBOIN design of Mu et al. (2019) decides from toxicity grades that
carry scores, such as the equivalent toxicity score, instead of from the
DLT alone; with the two scores 0 and 1 its trials are those of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md).
The gBOIN-ET design of Takeda et al. (2022) does the same for the
optimal biological dose: toxicity grades and efficacy grades carry
scores, and the mean scores take the place of the DLT and response rates
of BOIN-ET
([`sim_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md)).
Its time-to-event version, TITE-gBOIN-ET (Takeda et al., 2023), enrolls
the next cohort while earlier patients are still assessed
([`sim_tite_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md)).
For two drugs given together, the waterfall design of Zhang and Yuan
(2016) finds the MTD contour, one MTD at every dose level of one of the
drugs, by a sequence of single-agent BOIN subtrials
([`sim_waterfall()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md));
it follows
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
with `mtd.contour = TRUE`. The U-BOIN design of Zhou, Lee and Yuan
(2019) finds the optimal biological dose from the posterior mean utility
of the joint outcome of a patient, after a first stage that runs as the
BOIN design
([`sim_uboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin.md)).

Each of these designs is compared with the tables of its article and,
where one exists, with a reference implementation in another R package,
and its engine agrees trial by trial with a separate implementation in
Python; the sections below give the results.

The development version adds ten more. The PoP design of Fu, Zhou and
Lee (2025) decides from a predictive Bayes factor in the place of a
fixed interval
([`sim_pop()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md)).
The BOIN-CS design of Chen, Zhou et al. (2026) runs the drug-combination
design on selected combinations of the dose matrix, given by `dose_set`
in
[`sim_comb_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md),
and BOIN-CE, from the same article, changes the direction of a
de-escalation (`explore_deescalation`). The iBOIN-ET design of Zhao, Liu
and Takeda (2023) brings prior information on both the toxicity and the
efficacy into the boundaries of BOIN-ET
([`sim_iboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md));
without it the trials are those of
[`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md).
PKBOIN-12 and TITE-PKBOIN-12 (Sun and Tu, 2025) add the pharmacokinetic
outcomes of the patients to BOIN12 and TITE-BOIN12
([`sim_pkboin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md),
[`sim_tite_pkboin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md)).
The seamless two-stage design of Takeda, Zhu, Yimer and Hirakawa (2026)
goes on after BF-BOIN-ET with a second stage that compares two doses,
with futility and efficacy stopping
([`sim_two_stage_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)).
BOIN-MC (Takeda and Kojima, 2026) finds the optimal dose of a drug alone
and then, in the same trial, together with a second drug
([`sim_boin_mc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md)).
BARD (Zhao, Liu, Lin and Yuan, 2025) goes on after BF-BOIN with a second
stage that balances the prognostic factors between the MTD and the dose
below it
([`sim_bard()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md)).
MAB-BOIN (Kojima and Takeda, 2026) backfills patients to the dose that a
multi-armed bandit algorithm chooses from the responses so far
([`sim_mab_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md)).
They are checked in the same way.

The development version also serves the conduct of a trial with every
design. Where the decisions fit in a table, there is a function for it,
with a figure for a protocol or a presentation:
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) takes the
decision tables and boundaries of iBOIN, gBOIN, PoP, BOIN-ET, iBOIN-ET,
gBOIN-ET, TITE-BOIN-ET, TITE-gBOIN-ET, BOIN12, U-BOIN and the two-stage
design, as it does those of BOIN and TITE-BOIN. For the other designs, a
function such as
[`bf_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md)
takes the data of the trial and returns the next dose with the reason;
[`vignette("simFastBOIN-next-dose")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md)
lists them.

For every design but the waterfall design,
[`oc_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md),
[`oc_results()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_results.md)
and
[`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
set the operating characteristics of several designs and scenarios side
by side and judge them against the true MTDs and OBDs, with
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods;
[`vignette("simFastBOIN-comparison")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-comparison.md)
applies them to every family of designs. With `paired = TRUE`, new in
the development version, the simulation functions treat the same
simulated patients in every design, the potential outcome simulation of
Sweeting et al. (2025), and
[`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
estimates the difference between similar designs from far fewer trials.

Many articles compare designs on average over thousands of scenarios
generated at random.
[`random_tox_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
and
[`random_tox_resp_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
generate such scenarios, and
[`sim_random_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
simulates any design of the package over all of them in one call, which
takes little longer than the simulation of one scenario; see
[`vignette("simFastBOIN-random-scenarios")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-random-scenarios.md).

## Installation

The released version, from CRAN:

``` r

install.packages("simFastBOIN")
```

The development version, from GitHub:

``` r

# install.packages("pak")
pak::pak("gosukehommaEX/simFastBOIN")
```

Since version 2.0.0 the package contains compiled code, so a working C++
toolchain is needed to install from source (Rtools on Windows, Xcode
command line tools on macOS).

## Quick start

``` r

library(simFastBOIN)

oc <- sim_boin(
  target = 0.30,
  p_true = c(0.05, 0.15, 0.30, 0.45, 0.60),
  n_cohort = 10,
  cohort_size = 3,
  n_trials = 10000,
  seed = 123
)

oc
```

Compare several dose-toxicity scenarios under the same design:

``` r

sim_boin_multi(
  target = 0.30,
  scenarios = list(
    "MTD at dose 2"   = c(0.15, 0.30, 0.45, 0.60, 0.75),
    "MTD at dose 4"   = c(0.02, 0.06, 0.15, 0.30, 0.50),
    "All doses toxic" = c(0.40, 0.55, 0.65, 0.75, 0.85)
  ),
  n_cohort = 10,
  cohort_size = 3,
  n_trials = 10000,
  seed = 123
)
```

Look at the boundaries the design will actually use:

``` r

print(boin_boundary(target = 0.30, max_n = 18, extrasafe = TRUE), cohort_size = 3)
```

Read the dose decisions off a table, or off a figure for a protocol:

``` r

decisions <- boin_decision_table(target = 0.30, max_n = 18)

print(decisions, cohort_size = 3)
plot(decisions)                      # needs ggplot2
```

When toxicity can appear late, or patients arrive faster than they can
be assessed, use the time-to-event design. Its decisions also depend on
how long the pending patients have been followed:

``` r

tite <- tite_boin_decision_table(target = 0.30, max_n = 15)
print(tite, cohort_size = 3)

sim_tite_boin(
  target = 0.30,
  p_true = c(0.05, 0.15, 0.30, 0.45, 0.60),
  n_cohort = 10,
  cohort_size = 3,
  window = 3,          # a three month assessment window
  accrual_rate = 2,    # two patients a month
  n_trials = 10000,
  seed = 123
)
```

To backfill patients to lower doses while the escalation waits, give the
response probabilities as well:

``` r

sim_bf_boin(
  target = 0.25,
  p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
  p_resp = c(0.10, 0.20, 0.30, 0.45, 0.58),
  n_cohort = 10,
  cohort_size = 3,
  window = 1,          # a one month assessment window
  accrual_rate = 3,    # three patients a month
  n_earlystop = 9,
  n_trials = 10000,
  seed = 123
)
```

For two drugs given together, give the true DLT rates as a matrix, with
the levels of drug A in the rows and those of drug B in the columns:

``` r

sim_comb_boin(
  target = 0.25,
  p_true = matrix(c(0.02, 0.04, 0.08, 0.14,
                    0.08, 0.25, 0.42, 0.48,
                    0.25, 0.45, 0.50, 0.60), nrow = 3, byrow = TRUE),
  n_cohort = 16,
  cohort_size = 3,
  n_trials = 10000,
  seed = 123
)
```

## Functions

**Design**

| Function | Purpose |
|----|----|
| [`boin_lambda()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_lambda.md) | Escalation and de-escalation interval boundaries |
| [`boin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md) | Integer decision boundaries by sample size |
| [`boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md) | Decision table indexed by DLTs and patients |
| [`boin_stopping_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_stopping_table.md) | Safety stopping boundary as a two-row table |

**Simulation**

| Function | Purpose |
|----|----|
| [`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md) | Operating characteristics for one scenario |
| [`sim_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md) | Operating characteristics across scenarios |
| [`boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md) | Raw trial data from the engine |
| [`boin_isotonic()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_isotonic.md) | Isotonic estimates of the dose-toxicity curve |
| [`boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md) | MTD selection from completed trials |

**Prior information (iBOIN)**

| Function | Purpose |
|----|----|
| [`iboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md) | Boundaries by dose and sample size from a skeleton and a prior effective sample size, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_iboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin.md) | Operating characteristics for one scenario |
| [`sim_iboin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_multi.md) | Operating characteristics across scenarios |
| [`iboin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_simulate.md) | Raw trial data from the engine |
| [`iboin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_select_mtd.md) | MTD selection with or without the prior information |

**Toxicity grades (gBOIN)**

| Function | Purpose |
|----|----|
| [`gboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md) | Boundaries of the total toxicity score by sample size, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_gboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin.md) | Operating characteristics for one scenario of grade probabilities |
| [`sim_gboin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_multi.md) | Operating characteristics across scenarios |
| [`gboin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_simulate.md) | Raw trial data from the engine, with the patients of each grade |
| [`gboin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_select_mtd.md) | MTD selection from the total scores |

**Predictive Bayes factor (PoP)**

| Function | Purpose |
|----|----|
| [`pop_cutoff()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_cutoff.md) | Cutoffs of the predictive Bayes factor from the losses of wrong decisions |
| [`pop_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md) | Integer decision boundaries by sample size |
| [`pop_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md) | Decision table indexed by DLTs and patients, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_pop()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md) | Operating characteristics for one scenario |
| [`sim_pop_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop_multi.md) | Operating characteristics across scenarios |
| [`pop_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_simulate.md) | Raw trial data from the engine |

**Time-to-event BOIN (TITE-BOIN)**

| Function | Purpose |
|----|----|
| [`tite_boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md) | Decision table with pending patients, for either method |
| [`sim_tite_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin.md) | Operating characteristics, trial duration and suspensions of accrual |
| [`sim_tite_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_multi.md) | The same across scenarios |
| [`tite_boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_simulate.md) | Raw trial data from the time-to-event engine |

**Backfilling (BF-BOIN and BE-BOIN)**

| Function | Purpose |
|----|----|
| [`sim_bf_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md) | Operating characteristics of BF-BOIN, with backfilled patients, responses and trial duration |
| [`sim_bf_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_multi.md) | The same across scenarios |
| [`bf_boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_simulate.md) | Raw trial data from the BF-BOIN engine |
| [`sim_be_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin.md) | Operating characteristics of BE-BOIN, backfilling with the time-to-event design |
| [`sim_be_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin_multi.md) | The same across scenarios |
| [`be_boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_simulate.md) | Raw trial data from the BE-BOIN engine |

**Two doses in a second stage after BF-BOIN (BARD)**

| Function | Purpose |
|----|----|
| [`sim_bard()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md) | Operating characteristics of the two stages, with the selection of the OBD and the balance of the prognostic factors |
| [`sim_bard_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md) | The same across scenarios |
| [`bard_randomize()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md) | Assignment probabilities of the next patient of the second stage |
| [`bard_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md) | OBD selection from the two doses of the second stage |

**Drug combinations**

| Function | Purpose |
|----|----|
| [`sim_comb_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md) | Operating characteristics of the BOIN drug-combination design for one matrix of DLT rates, or for selected combinations of it (BOIN-CS and BOIN-CE) |
| [`sim_comb_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin_multi.md) | The same across scenarios |
| [`comb_boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_simulate.md) | Raw trial data from the drug-combination engine |
| [`comb_boin_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_select_mtd.md) | MTD combination selection from completed trials |
| [`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md) | Combination for the next cohort of a trial in progress, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |

**MTD contour of a drug combination (waterfall)**

| Function | Purpose |
|----|----|
| [`sim_waterfall()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md) | Operating characteristics of the waterfall design for one matrix of DLT rates |
| [`sim_waterfall_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall_multi.md) | The same across scenarios |
| [`waterfall_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_simulate.md) | Raw trial data from the waterfall engine |
| [`waterfall_select_mtd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_select_mtd.md) | Selection of the MTD contour from completed trials |

**Optimal biological dose (BOIN-ET)**

| Function | Purpose |
|----|----|
| [`boin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md) | Boundaries of the BOIN-ET design for the DLT and the response, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md) | Decision table indexed by DLTs and responses, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md) | Operating characteristics with the selection of the optimal biological dose (OBD) |
| [`sim_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md) | The same across scenarios |
| [`boin_et_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md) | Raw trial data from the BOIN-ET engine |
| [`boin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md) | OBD selection from completed trials |
| [`sim_tite_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md) | Operating characteristics of the time-to-event TITE-BOIN-ET design |
| [`sim_tite_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et_multi.md) | The same across scenarios |
| [`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md) | Decision table of TITE-BOIN-ET by the effective number of patients, and of TITE-gBOIN-ET with the scores of the categories, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`tite_boin_et_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_simulate.md) | Raw trial data from the TITE-BOIN-ET engine |
| [`sim_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md) | Operating characteristics of the backfill BF-BOIN-ET design |
| [`sim_bf_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et_multi.md) | The same across scenarios |

**Backfilling by multi-armed bandits (MAB-BOIN)**

| Function | Purpose |
|----|----|
| [`sim_mab_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md) | Operating characteristics with the epsilon-greedy, upper confidence bound or Thompson sampling algorithm |
| [`sim_mab_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin_multi.md) | The same across scenarios |

**Prior information for the optimal biological dose (iBOIN-ET)**

| Function | Purpose |
|----|----|
| [`iboin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md) | Boundaries by dose and sample size from skeletons of the DLT and of the response and a prior effective sample size, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_iboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md) | Operating characteristics with the selection of the OBD |
| [`sim_iboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et_multi.md) | The same across scenarios |
| [`iboin_et_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_simulate.md) | Raw trial data from the engine |

**Two-stage design with backfill (BF-BOIN-ET and a second stage)**

| Function | Purpose |
|----|----|
| [`two_stage_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md) | Futility and efficacy boundaries of the second stage with the highest power under a limit on the type I error rate, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_two_stage_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md) | Operating characteristics of the two stages, with the selection of the OBD |
| [`sim_two_stage_bf_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et_multi.md) | The same across scenarios |

**Optimal biological dose from grades (gBOIN-ET and TITE-gBOIN-ET)**

| Function | Purpose |
|----|----|
| [`gboin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md) | Limits of the total toxicity and efficacy scores by the number of patients at a dose, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md) | Operating characteristics for one scenario of probabilities of toxicity and efficacy categories |
| [`sim_gboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et_multi.md) | The same across scenarios |
| [`gboin_et_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_simulate.md) | Raw trial data from the gBOIN-ET engine, with the patients of each category |
| [`gboin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_select_obd.md) | OBD selection from the total scores, with the linear fractional polynomial of the article |
| [`sim_tite_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md) | Operating characteristics of the time-to-event TITE-gBOIN-ET design |
| [`sim_tite_gboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et_multi.md) | The same across scenarios |
| [`tite_gboin_et_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_simulate.md) | Raw trial data from the TITE-gBOIN-ET engine |

**Optimal biological dose by the utility of the joint outcome (U-BOIN)**

| Function | Purpose |
|----|----|
| [`uboin_utility_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_utility_table.md) | Posterior mean utility and admissibility of a dose for every outcome of its patients, with a [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method |
| [`sim_uboin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin.md) | Operating characteristics for one scenario of DLT and response probabilities |
| [`sim_uboin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin_multi.md) | The same across scenarios |
| [`uboin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_simulate.md) | Raw trial data from the U-BOIN engine |
| [`uboin_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_select_obd.md) | OBD selection from completed trials |

**Optimal biological dose (BOIN12 and TITE-BOIN12)**

| Function | Purpose |
|----|----|
| [`boin12_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md) | Desirability score table indexed by patients, DLTs and responses, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`sim_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md) | Operating characteristics with the selection of the OBD |
| [`sim_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12_multi.md) | The same across scenarios |
| [`boin12_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_simulate.md) | Raw trial data from the BOIN12 engine |
| [`boin12_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_select_obd.md) | OBD selection from completed trials |
| [`sim_tite_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12.md) | Operating characteristics of the time-to-event TITE-BOIN12 design |
| [`sim_tite_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12_multi.md) | The same across scenarios |
| [`tite_boin12_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_simulate.md) | Raw trial data from the TITE-BOIN12 engine |

**Optimal biological dose with pharmacokinetic outcomes (PKBOIN-12 and
TITE-PKBOIN-12)**

| Function | Purpose |
|----|----|
| [`sim_pkboin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md) | Operating characteristics of PKBOIN-12 with the selection of the OBD |
| [`sim_pkboin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12_multi.md) | The same across scenarios |
| [`pkboin12_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md) | Raw trial data from the PKBOIN-12 engine |
| [`sim_tite_pkboin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md) | Operating characteristics of the time-to-event TITE-PKBOIN-12 design |
| [`sim_tite_pkboin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12_multi.md) | The same across scenarios |
| [`tite_pkboin12_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_simulate.md) | Raw trial data from the TITE-PKBOIN-12 engine |
| [`pkboin12_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_select_obd.md) | OBD selection from completed trials |

**Optimal biological dose combinations (Comb-BOIN12 and
TITE-Comb-BOIN12)**

| Function | Purpose |
|----|----|
| [`sim_comb_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12.md) | Operating characteristics with the selection of the OBD combination |
| [`sim_comb_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12_multi.md) | The same across scenarios |
| [`comb_boin12_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_simulate.md) | Raw trial data from the Comb-BOIN12 engine |
| [`comb_boin12_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_select_obd.md) | OBD combination selection from completed trials |
| [`sim_tite_comb_boin12()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12.md) | Operating characteristics of the time-to-event TITE-Comb-BOIN12 design |
| [`sim_tite_comb_boin12_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12_multi.md) | The same across scenarios |
| [`tite_comb_boin12_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_simulate.md) | Raw trial data from the TITE-Comb-BOIN12 engine |

**Optimal dose combinations (BOIN-ETC)**

| Function | Purpose |
|----|----|
| [`sim_boin_etc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md) | Operating characteristics of BOIN-ETC1, 2 or 3 with the selection of the optimal dose combination |
| [`sim_boin_etc_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc_multi.md) | The same across scenarios |
| [`boin_etc_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_simulate.md) | Raw trial data from the BOIN-ETC engine |
| [`boin_etc_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_select_obd.md) | Optimal dose combination selection from completed trials |

**Optimal dose of a drug alone and in a combination (BOIN-MC)**

| Function | Purpose |
|----|----|
| [`sim_boin_mc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md) | Operating characteristics with the selection of the OBD, a dose of drug A alone or a combination |
| [`sim_boin_mc_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md) | The same across scenarios |
| [`boin_mc_next_subtrial()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md) | Combinations of the next subtrial of a trial in progress, with [`print()`](https://rdrr.io/r/base/print.html) and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |
| [`boin_mc_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md) | OBD selection from completed trials |

**The next dose of a trial**

| Function | Design |
|----|----|
| [`bf_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md) | BF-BOIN, and the first stage of BARD |
| [`be_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_next.md) | BE-BOIN |
| [`gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md) | gBOIN-ET |
| [`tite_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md) | TITE-BOIN-ET |
| [`tite_gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md) | TITE-gBOIN-ET |
| [`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md) | BF-BOIN-ET, and a subtrial of BOIN-MC |
| [`mab_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md) | MAB-BOIN |
| [`two_stage_bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md) | First stage of the two-stage design, and the doses of its second stage |
| [`tite_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_next.md) | TITE-BOIN12 |
| [`pkboin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_next.md) | PKBOIN-12 |
| [`tite_pkboin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_next.md) | TITE-PKBOIN-12 |
| [`comb_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_next.md) | Comb-BOIN12 |
| [`tite_comb_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_next.md) | TITE-Comb-BOIN12 |
| [`boin_etc_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_next.md) | BOIN-ETC |
| [`waterfall_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_next.md) | Waterfall |

**3+3 design**

| Function | Purpose |
|----|----|
| [`oc_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md) | Operating characteristics in closed form |
| [`sim_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_3p3.md) | The same by simulation, as a check on the closed form |
| [`decision_table_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/decision_table_3p3.md) | Decision table of the design |

**Tables and figures**

| Function | Purpose |
|----|----|
| [`oc_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md) | True scenarios with the utilities and the true MTDs and OBDs |
| [`oc_results()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_results.md) | Results of several designs and scenarios in one long table |
| [`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md) | Several designs judged against the true doses: correct selection, overdosing, sample size |
| [`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md) | Differences between designs with their Monte Carlo errors, most precise for designs simulated with `paired = TRUE` |

**Simulation over random scenarios**

| Function | Purpose |
|----|----|
| [`random_tox_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md) | Many scenarios of DLT probabilities generated at random |
| [`random_tox_resp_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md) | The same with response probabilities |
| [`sim_random_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md) | Operating characteristics of any design over many scenarios in one call; the results go to [`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md) and [`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md) |

## Design options

| Argument | Effect |
|----|----|
| `titration` | Treat one patient per dose until the first DLT, then switch to full cohorts |
| `titration_doses` | Stop the titration at this dose; with `n_earlystop = 6`, the accelerated BOIN design of Kojima et al. (2024) |
| `extrasafe` | Add a stopping rule at the lowest dose that triggers before elimination |
| `bound_mtd` | Refuse to select a dose whose estimate exceeds the de-escalation boundary |
| `n_earlystop` | Stop once the current dose has accrued this many patients and the design would stay |
| `start_dose` | Dose level for the first cohort, ignored under `titration` |
| `stay_on_1_of_3` | Make one DLT out of three a stay rather than a de-escalation |
| `min_mtd_sample` | Smallest number of patients for a dose to be eligible as the MTD |

Note that `n_earlystop` defaults to 18 here, whereas
[`BOIN::get.oc()`](https://rdrr.io/pkg/BOIN/man/get.oc.html) defaults to
100, which in practice switches the rule off. Set it explicitly when
comparing the two.

## Prior information: the iBOIN design

The iBOIN design of Zhou et al. (2021) brings prior information on the
DLT probability of every dose, a skeleton and a prior effective sample
size, into the decision boundaries, which then depend on the dose and
approach those of the BOIN design as patients are treated there. Dose
elimination and the safety stopping rule keep the uniform prior of the
BOIN design, so that a misleading skeleton cannot weaken them.

``` r

bd <- iboin_boundary(target = 0.30, skeleton = c(0.10, 0.19, 0.30, 0.42, 0.54),
                     prior_ess = 3, max_n = 30)
print(bd, cohort_size = 3)
plot(bd, cohort_size = 3)            # needs ggplot2

oc <- sim_iboin(
  target = 0.30, p_true = c(0.08, 0.15, 0.31, 0.45, 0.55),
  skeleton = c(0.10, 0.19, 0.30, 0.42, 0.54), prior_ess = 3,
  n_cohort = 10, cohort_size = 3, n_earlystop = 100, n_trials = 10000
)
oc
```

The article gives two ways to select the MTD, with and without the prior
information, and does not say which one its simulations use; they are
reproduced with the prior information, the default
(`select_with_prior`). `robust = TRUE` gives the robust prior of the
article. Without prior information the trials are those of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
for the same seed.

How the implementation is checked:

- [`iboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md)
  reproduces the 100 boundaries of Table 1 of Zhou et al.
  2021. exactly, and `inst/reproduce/reproduce_Zhou2021.R` sets the
        simulations beside the rows BOIN, iBOIN and iBOINR of Table S.1
        of its supporting information: 144 of the 150 values lie within
        simulation error, and the other six, the percentage of patients
        above the MTD in two scenarios, are explained by the definition
        of that published quantity.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.

## Toxicity grades: the gBOIN design

The gBOIN design of Mu et al. (2019) decides from toxicity grades that
carry scores, such as the equivalent toxicity score, instead of from the
DLT alone. The scores are divided by their maximum, and the mean score
at the current dose is compared with the boundaries of the BOIN design;
the target is on the same scale.

``` r

bd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
                     max_n = 30)
print(bd, cohort_size = 3)             # boundaries of the total score
plot(bd, cohort_size = 3)

p_grade <- rbind(                      # grades 0 or 1, 2, 3 and 4
  c(0.83, 0.75, 0.62, 0.51, 0.34, 0.19),
  c(0.12, 0.15, 0.18, 0.19, 0.16, 0.11),
  c(0.04, 0.07, 0.11, 0.14, 0.15, 0.11),
  c(0.01, 0.03, 0.09, 0.16, 0.35, 0.59)
)
oc <- sim_gboin(
  target = 0.47 / 1.5, p_grade = p_grade, score = c(0, 0.5, 1, 1.5),
  n_cohort = 10, cohort_size = 3, n_earlystop = 100, n_trials = 10000
)
oc
```

A dose is eliminated when the posterior probability that its mean score
exceeds the target is above the cutoff (`elim_rule = "posterior"`, the
rule of the article); `elim_rule = "count"` applies the elimination
boundary of the number of DLTs to the total score, as the
‘UnifiedDoseFinding’ package does. With two categories scored 0 and 1
the trials are those of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
for the same seed.

How the implementation is checked:

- `inst/reproduce/reproduce_Mu2019.R` reproduces the 14 boundaries of
  Table 2 of Mu et al. (2019) and sets the simulations beside its Table
  5: 101 of the 120 cells lie within simulation error, three hold
  misprints, and 16 do not agree for a reason that was not found; 13 of
  these also lie outside the allowance when they are compared with the
  values of the ‘UnifiedDoseFinding’ package.
- With `elim_rule = "count"`, all 130 values of
  `inst/validation/compare-with-UnifiedDoseFinding.R` agree with that
  package within simulation error.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.

See
[`vignette("simFastBOIN-introduction")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-introduction.md)
for both designs.

## A predictive Bayes factor: the PoP design

The posterior predictive (PoP) design of Fu, Zhou and Lee (2025)
compares the current dose with the target by a predictive Bayes factor.
Below a first cutoff the dose changes, and below a second one the
current dose is also excluded, with all higher doses when it is too
toxic and with all lower doses when it is subtherapeutic. Like that of
BOIN, the rule fits in a table, but the interval in which a dose is
repeated becomes narrower as patients are treated there.

``` r

decisions <- pop_decision_table(target = 0.25, max_n = 18)
print(decisions, cohort_size = 3)
plot(decisions)                      # needs ggplot2

oc <- sim_pop(
  target = 0.25, p_true = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
  n_cohort = 12, cohort_size = 3, n_trials = 10000
)
oc
```

The two cutoffs default to those of the article, 2.5 and 5 / 24, and
[`pop_cutoff()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_cutoff.md)
derives others from the losses of the wrong decisions. The MTD is
selected as in the BOIN design.

How the implementation is checked:

- `inst/reproduce/reproduce_Fu2025.R` compares the package with Tables
  1, 2, 3, A1 and A2 of the article for PoP and BOIN: all 546 values are
  equal or lie within simulation error.
- `inst/validation/compare-with-PoPdesign.R` compares it with the
  ‘PoPdesign’ package of the authors: all 14,400 boundary values are
  equal, and all 104 simulated values agree within simulation error.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.

See
[`vignette("simFastBOIN-introduction")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-introduction.md).

## Late-onset toxicity: the TITE-BOIN design

| `method` | Pending outcomes handled by | Boundaries refer to | Default suspension rule |
|----|----|----|----|
| `"imputation"` | Single mean imputation (Yuan et al., 2018) | STFT | Suspend accrual when more than half of the patients at the dose are pending |
| `"ess"` | Effective sample size (Lin and Yuan, 2020) | ESS | Escalate only once two patients at the dose have completed the assessment |

STFT is the total follow-up time of the pending patients divided by the
length of the assessment window, and ESS adds to it the number of
patients who have completed the assessment. Neither table depends on the
length of the window. Both suspension rules can be set for either method
with `max_pending_ratio` and `min_completed`.

A simulation needs the length of the window and the accrual rate in the
same unit of time. Arrivals can be exponential (the default), uniform or
fixed, and the time to DLT Weibull, with a share `late_fraction` of the
DLTs in the second half of the window, or uniform. The follow-up of the
pending patients can be weighted by a piecewise uniform prior for the
time to DLT through `prior_weights`; both articles evaluate their
designs with equal weights, the default.

How the implementation is checked:

- [`tite_boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md)
  reproduces all 640 entries of Table 1 (target 0.2) of Yuan et
  al. (2018) and of Table S1 (target 0.3) of its supplementary appendix,
  and the dose decisions of the trial example in Figure 1 of that
  article. The published tables allow de-escalation when the observed
  DLT rate equals the target, which equation (5) of the appendix, read
  literally, does not; the package follows the tables.
- With no patient pending at any decision, the trials of
  [`tite_boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_simulate.md)
  and the summaries of
  [`sim_tite_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin.md)
  are identical to those of
  [`boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md)
  and
  [`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
  under the same seed.
- The simulated trials agree exactly with a separate implementation
  written in Python and run on a replica of R’s random number stream.

Neither article reports operating characteristics that can be reproduced
number for number: Yuan et al. (2018) give them as figures relative to
the 3+3 design and as averages over randomly generated scenarios, and
the tables of Lin and Yuan (2020) are for the keyboard and mTPI designs.

## Backfilling: BF-BOIN and BE-BOIN

In BF-BOIN the dose escalation proceeds in fully staggered cohorts with
the BOIN decision table. A patient who arrives while it waits is
backfilled to the highest lower dose that has not been eliminated, has
fewer than `n_cap` patients and has a response observed at or below it.
Backfilled doses whose DLT rate becomes too high are closed, and when
their data conflict with those of the current dose the escalation
decides from the pooled data. BE-BOIN applies the same rules around the
time-to-event design, with the suspension rules of Chen et al. (2025),
and imputes the pending patients in every estimate. The MTD is selected
from all patients, backfilled ones included.

Where the articles leave a detail of the simulation open, the package
offers an argument: `no_slot` (a patient with nowhere to go waits or is
turned away), `conflict_dose` (which conflicting dose anchors the pooled
estimate) and `resp_window`, `resp_late_fraction` and `resp_cor` (the
timing of responses and their correlation with DLTs).

How the implementation is checked:

- The operating characteristics of Table 4 of Zhao et al. (2024), twelve
  scenarios of BF-BOIN and five of BOIN, are reproduced within
  simulation error, durations included, with `stay_on_1_of_3 = TRUE`,
  `n_earlystop = 9`, `accrual = "uniform"` and `no_slot = "leave"`. The
  script `inst/validation/compare-with-Zhao2024.R` repeats the
  comparison.
- The trial examples of Zhao et al. (2024) and Chen et al. (2026) are
  replayed patient by patient.
- When no dose is opened for backfilling the trials are identical to
  those of
  [`boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md)
  and
  [`tite_boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_simulate.md)
  under the same seed.
- The simulated trials agree exactly with a separate implementation
  written in Python and run on a replica of R’s random number stream.

See
[`vignette("simFastBOIN-backfill")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-backfill.md)
for the rules, the choices made where the articles are silent, and the
comparison with Table 4.

## Two doses after BF-BOIN: the BARD design

The BARD design of Zhao, Liu, Lin and Yuan (2025) goes on after BF-BOIN,
in the same trial, with a second stage at the MTD and the dose below it,
until 40 patients have been treated at the two doses, those of the first
stage included. New patients are assigned by minimization, which
balances the known prognostic factors over the patients of both stages.
The optimal biological dose (OBD) is the lower dose when its response
rate is at most 5 points below that of the MTD, or the dose with the
higher utility.

``` r

oc <- sim_bard(
  target = 0.25,
  p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
  p_resp = c(0.152, 0.181, 0.349, 0.439, 0.519),
  n_cohort = 10, cohort_size = 3, window = 1, accrual_rate = 3,  # months
  n_earlystop = 9, stay_on_1_of_3 = TRUE, accrual = "uniform",
  no_slot = "leave", n_trials = 10000
)
oc
```

How the implementation is checked:

- `inst/reproduce/reproduce_Zhao2025.R` compares BARD, its comparator
  BOIN-SR and a full Pocock-Simon randomization with the tables of the
  article: 458 of the 464 values lie within simulation error, and the
  other six are explained, two by differences equal to the margin, which
  the article compares in double precision, and four by misprints in the
  supporting information.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers, and with the same
  seed the first stage is the trial of
  [`sim_bf_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md).

See
[`vignette("simFastBOIN-backfill")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-backfill.md).

## Drug combinations

[`sim_comb_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md)
implements the design of Lin and Yin (2017) as the BOIN package does in
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
with `mtd.contour = FALSE`, including the details that the package adds
to the article: a candidate’s posterior probability is increased by
0.0005 per patient treated there, the trial can stop at `n_earlystop`,
and the MTD is selected from `(y + 0.05) / (n + 0.1)` smoothed by
[`Iso::biviso()`](https://rdrr.io/pkg/Iso/man/biviso.html). Note that
`n_earlystop` defaults to 18 here, whereas
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
defaults to 100.

How the implementation is checked:

- The example of Yan et al. (2020) is reproduced to the printed
  precision. The one average exactly half-way between two printed
  values, 1.905 patients at A2B4, is printed 1.90 in the article and
  1.91 by R 4.6.0.
- With the same seed, the results equal those of
  [`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
  exactly; the tests check nine settings, and
  `inst/validation/compare-comb-with-BOIN.R` 200 configurations.
- The simulated trials agree exactly with a separate implementation
  written in Python and run on a replica of R’s random number stream.
- `inst/validation/compare-with-LinYin2017.R` sets the results beside
  Tables 2 and 3 of Lin and Yin (2017), whose rules differ in some
  details.

To run a trial,
[`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md)
gives the combination for the next cohort from the numbers of patients
and DLTs observed so far. It takes its decision with the same C++ code
as the simulations, so the trial follows the rules whose operating
characteristics
[`sim_comb_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md)
reports.
[`BOIN::next.comb()`](https://rdrr.io/pkg/BOIN/man/next.comb.html)
differs from the simulations of
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
in a few rules, which the help page of
[`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md)
lists.

``` r

nxt <- comb_boin_next(
  target = 0.25,
  n_pts = matrix(c(6, 6, 0, 0,
                   3, 3, 0, 0,
                   0, 0, 0, 0), nrow = 3, byrow = TRUE),
  n_tox = matrix(c(0, 1, 0, 0,
                   1, 2, 0, 0,
                   0, 0, 0, 0), nrow = 3, byrow = TRUE),
  current = c(2, 2)
)
nxt        # de-escalate to A1B2
plot(nxt)  # the dose matrix with the data and the decision
```

A trial can be limited to selected combinations of the matrix, the
BOIN-CS design of Chen, Zhou et al. (2026). `dose_set` marks them, and
escalation, de-escalation and the selection of the MTD stay within the
set:

``` r

p_true <- matrix(c(0.05, 0.10,   NA,   NA,
                     NA, 0.12, 0.20,   NA,
                     NA,   NA, 0.22, 0.30,
                     NA,   NA, 0.50, 0.55), nrow = 4, byrow = TRUE)
sim_comb_boin(
  target = 0.30, p_true = p_true, dose_set = !is.na(p_true),
  n_cohort = 15, cohort_size = 3, n_earlystop = 9, n_trials = 10000
)
```

With `explore_deescalation = TRUE`, the BOIN-CE design of the article, a
de-escalation goes to the combination without patients when the other
one has some. `inst/reproduce/reproduce_Chen2026.R` compares BOIN-CS,
BOIN-CE and the design on the full matrix with the 14 scenarios of the
article: 327 of the 332 cells lie within simulation error, and the other
five are explained by the program of the authors, which escalates to an
eliminated combination when it is the only candidate. The trials agree
exactly with a separate implementation in Python, fed with the same
random numbers.

See
[`vignette("simFastBOIN-combination")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-combination.md).

## The MTD contour: the waterfall design

Several combinations of two drugs can have a DLT probability close to
the target. The waterfall design of Zhang and Yuan (2016) looks for the
MTD contour, one MTD at every dose level of drug A, by dividing the dose
matrix into subtrials run with the single-agent BOIN design.
[`sim_waterfall()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md)
follows
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
with `mtd.contour = TRUE`, the implementation of the authors in the BOIN
package, including four rules that the article does not describe and
that the help page lists.

``` r

p_true <- matrix(c(0.01, 0.04, 0.11, 0.15, 0.30,
                   0.03, 0.05, 0.13, 0.30, 0.50,
                   0.07, 0.10, 0.30, 0.48, 0.54), nrow = 3, byrow = TRUE)
oc <- sim_waterfall(target = 0.30, p_true = p_true, cohort_size = 3,
                    n_trials = 10000)
oc  # the selection of every combination and of the whole contour
```

When a subtrial ends without a candidate MTD,
[`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
drops its data from the counts; the package keeps them, and
`boin_compatible = TRUE` drops them. A trial selects one combination at
every level of drug A, so the results do not enter
[`oc_results()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_results.md)
and
[`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md),
which assume one selected dose per trial.

How the implementation is checked:

- `inst/reproduce/reproduce_Zhang2016.R` sets the simulations beside
  Tables IV, V and S1 of Zhang and Yuan (2016): with
  `boin_compatible = TRUE` and the default seed of
  [`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html),
  all 398 cells are equal to the printed digits.
- With `boin_compatible = TRUE` and the same seed, all 870 values of
  `inst/validation/compare-waterfall-with-BOIN.R`, in 20 settings, are
  equal to those of
  [`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html).
- The simulated trials agree exactly with a transcription of
  [`BOIN::get.oc.comb()`](https://rdrr.io/pkg/BOIN/man/get.oc.comb.html)
  in Python, fed with the same random numbers.

See
[`vignette("simFastBOIN-combination")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-combination.md).

## Optimal biological dose: the BOIN-ET design

For targeted and immune therapies the aim is often the optimal
biological dose (OBD), which weighs the response against the toxicity,
rather than the MTD. The BOIN-ET design of Takeda, Taguri and Morita
(2018) decides the next dose from both the DLT rate and the response
rate at the current dose, with boundaries `lambda1`, `lambda2` and
`eta1` that minimize the probability of an incorrect decision, and
selects the OBD at the end of the trial.

``` r

decisions <- boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                    n = c(3, 6))
decisions
plot(decisions)

oc <- sim_boin_et(
  target = 0.30, target_resp = 0.60,
  p_true = c(0.05, 0.15, 0.25, 0.30, 0.35, 0.40),
  p_resp = c(0.05, 0.35, 0.55, 0.65, 0.75, 0.70),
  n_cohort = 12, cohort_size = 3, n_trials = 10000
)
oc
```

The rules follow the ‘boinet’ package (Yamaguchi, Takeda and Maruo,
2025), the reference implementation of the authors: the boundary search
of
[`boinet::gridoptim()`](https://rdrr.io/pkg/boinet/man/gridoptim.html),
the admissibility of a dose re-derived after every cohort, and the
estimators and selection rules of
[`boinet::obd.select()`](https://rdrr.io/pkg/boinet/man/obd.select.html)
(observed rates, model-averaged unimodal isotonic regression or
fractional polynomial logistic regression; the highest response up to
the estimated MTD or one of three utilities). The trial runs in C++ and
the OBD selection too; the model-based estimates are computed once for
every distinct set of final data.
[`boin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md)
selects the OBD from completed trials.

Two rules differ from ‘boinet’, to keep to Takeda et al. (2018), who do
not allow dose skipping during escalation: a dose excluded by its DLT
data also excludes every higher dose, as in the later BF-BOIN-ET design
of the same group, and an escalation from the highest dose ends the
trial when that dose is excluded. `boinet_compatible = TRUE` applies the
rules of ‘boinet’.

The time-to-event version, TITE-BOIN-ET (Takeda, Morita and Taguri,
2020), lets patients arrive while others are still assessed, and the
backfill version, BF-BOIN-ET (Takeda, Zhu and Hirakawa, 2025), treats
the patients who arrive in the meantime at lower doses with a promising
response rate:

``` r

oc <- sim_tite_boin_et(
  target = 0.30, target_resp = 0.60,
  p_true = c(0.05, 0.15, 0.25, 0.30, 0.35, 0.40),
  p_resp = c(0.05, 0.35, 0.55, 0.65, 0.75, 0.70),
  n_cohort = 12, cohort_size = 3, window = 30, resp_window = 45,
  accrual_rate = 1 / 10, n_trials = 10000
)

oc_bf <- sim_bf_boin_et(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.03, 0.05, 0.20, 0.22, 0.45),
  p_resp = c(0.05, 0.10, 0.50, 0.68, 0.70),
  n_cohort = 10, cohort_size = 3, window = 1, accrual_rate = 3,
  n_trials = 10000
)
```

The rules follow
[`boinet::tite.boinet()`](https://rdrr.io/pkg/boinet/man/tite.boinet.html)
and
[`bfboinet::get.oc.backboinet()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet.html).

How the implementation is checked:

- The boundaries 0.14, 0.35 and 0.48 and the decision tables of Table 2
  of Takeda et al. (2018) are reproduced exactly, and
  `inst/reproduce/reproduce_Takeda2018.R` sets the simulations beside
  Table 3. `inst/reproduce/reproduce_Takeda2020.R` does the same for
  Table 2 of Takeda et al. (2020), whose simulations did not wait for
  finished assessments (`min_completed_share = 0`), and
  `inst/reproduce/reproduce_Takeda2025.R` for Tables 1 and 2 of Takeda
  et al. (2025). In scenario 11 of the 2018 and 2020 articles the tables
  print a response rate of 0.55 at the lowest dose and Figure 2 shows
  0.05; the published results agree with 0.05, which the scripts use.
- The tests compare the boundaries with
  [`boinet::gridoptim()`](https://rdrr.io/pkg/boinet/man/gridoptim.html)
  and the OBD of simulated trials with
  [`boinet::obd.select()`](https://rdrr.io/pkg/boinet/man/obd.select.html):
  the same dose is selected in every trial, except that doses whose
  utilities are equal as fractions tie here, where rounding error
  decides between them in ‘boinet’.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.
- `inst/validation/compare-with-boinet.R` compares the operating
  characteristics with
  [`boinet::boinet()`](https://rdrr.io/pkg/boinet/man/boinet.html) and
  [`boinet::tite.boinet()`](https://rdrr.io/pkg/boinet/man/tite.boinet.html),
  and `inst/validation/compare-with-bfboinet.R` with
  [`bfboinet::get.oc.backboinet()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet.html).
  The packages draw their random numbers differently, so they agree in
  distribution, not trial by trial.
- The TITE-BOIN-ET and BF-BOIN-ET engines agree exactly with separate
  Python implementations of the R code of ‘boinet’ and ‘bfboinet’.

For two drugs given together,
[`sim_boin_etc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md)
runs BOIN-ET in subtrials of the dose matrix, the BOIN-ETC design of
Kakizume et al. (2024). `inst/reproduce/reproduce_Kakizume2024.R`
compares it with the tables of the article and
`inst/validation/compare-with-BOINETC.R` with the code of the authors.

See
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md)
for the decision rules, the selection of the OBD, the dose moves that
differ from ‘boinet’, BOIN-ETC and the results of these checks.

## Backfilling by multi-armed bandits: the MAB-BOIN design

The MAB-BOIN design of Kojima and Takeda (2026) treats the choice of the
backfill dose as a multi-armed bandit problem: the patients who arrive
while a cohort is assessed go to the safe dose with the highest
posterior mean of the response rate (`"epsilon_greedy"`), the highest
upper confidence bound (`"ucb"`) or the highest draw from the posterior
distribution (`"thompson"`). The dose escalation is that of BOIN.

``` r

oc <- sim_mab_boin(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
  p_resp = c(0.05, 0.25, 0.50, 0.45, 0.40, 0.35),
  n_cohort = 12, cohort_size = 3, window = 30, resp_window = 45,  # days
  accrual_rate = 1 / 10, algorithm = "ucb", n_trials = 10000
)
oc
```

The safe doses follow the DLT rate at the current dose when the patient
arrives, the rule of the article and of its worked example. The tables
of the article follow other rules, those of the ‘bfboinet’ package,
which the arguments `safe_range`, `require_response` and
`backfill_extension` give. The fourth algorithm of the article, with a
logistic model of the response rate, is not provided, because the
article does not give the parameters of the prior distribution or the
method of sampling.

How the implementation is checked:

- `inst/reproduce/reproduce_Kojima2026.R` compares the three algorithms
  with Tables S3 to S6 of the supporting information, under the rules of
  ‘bfboinet’: all 720 judged cells lie within simulation error.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.
- The tests repeat the worked example of the supporting information with
  [`mab_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md).

See
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md).

## Prior information for the optimal biological dose: the iBOIN-ET design

The iBOIN-ET design of Zhao, Liu and Takeda (2023) is to BOIN-ET what
iBOIN is to BOIN: skeletons of prior DLT and response probabilities,
with a prior effective sample size, enter the boundaries, which then
depend on the dose and on the number of patients treated there. The
boundaries minimize the joint probability of an incorrect decision
(J-iBOIN-ET, `method = "joint"`) or that of the toxicity and of the
efficacy separately (M-iBOIN-ET, `method = "marginal"`), with or without
the robust prior of the article.

``` r

skeleton <- c(0.06, 0.18, 0.30, 0.47, 0.52)
skeleton_resp <- c(0.22, 0.33, 0.50, 0.61, 0.72)
bd <- iboin_et_boundary(target = 0.30, target_resp = 0.50, skeleton = skeleton,
                        skeleton_resp = skeleton_resp, prior_ess = 5,
                        max_n = 30)
bd
plot(bd, n = 6)  # the decisions for six patients at every dose

oc <- sim_iboin_et(
  target = 0.30, target_resp = 0.50,
  p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
  p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70),
  skeleton = skeleton, skeleton_resp = skeleton_resp, prior_ess = 5,
  n_cohort = 10, cohort_size = 3, cutoff_eli_resp = 0.99, n_trials = 10000
)
oc
```

How the implementation is checked:

- `inst/reproduce/reproduce_Zhao2023.R` reproduces the 210 decisions of
  Table 2 of the article and sets the simulations beside its Table 3.
  The published results do not agree with the exclusion rules of the
  article, the defaults, under which many more trials end without a
  dose, so the 550 cells are judged without exclusions: 528 lie within
  simulation error, and 22 are explained by a rule that ends the trial
  only when the lowest dose is too toxic. The article does not describe
  this rule, which was inferred from the published values.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers. Without prior
  information they are those of BOIN-ET.

See
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md).

## Two doses in a second stage: the seamless design with backfill

The design of Takeda, Zhu, Yimer and Hirakawa (2026) finds two doses
with BF-BOIN-ET, the estimated MTD and the lower dose with the highest
utility, and randomizes further patients to them in a second stage, with
looks for futility and for efficacy in both outcomes.
[`two_stage_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md)
finds the boundaries of the looks, those of the BOP2-FE design (Xu et
al., 2026), with the highest power under a limit on the type I error
rate.

``` r

limits <- two_stage_boundary(
  h0 = c(0.10, 0.15, 0.30, 0.45),  # response and DLT, response only,
  h1 = c(0.05, 0.45, 0.15, 0.35),  # DLT only, neither
  looks = c(24, 30, 36, 42, 48), type1_error = 0.10
)
limits
plot(limits)

oc <- sim_two_stage_bf_boin_et(
  target = 0.30, target_resp = 0.25,
  p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
  p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
  boundary = limits, window = 1, accrual_rate = 3,  # months
  n_trials = 10000
)
oc
```

The article was written with a function of the ‘bfboinet’ package that
departs from the text of the article in a few rules, listed in the help
page. The defaults follow the text except for four rules, also listed
there, and `bfboinet_compatible = TRUE` follows the package.

How the implementation is checked:

- `inst/reproduce/reproduce_Takeda2026.R` finds 35 of the 36 boundaries
  of the article; the other one differs by one DLT, because the authors
  search by simulation and the package computes the error rates exactly.
  With `bfboinet_compatible = TRUE` and the published boundaries, all
  3,192 simulated cells that are judged, in six settings, lie within
  simulation error.
- The simulated trials agree exactly with a separate implementation
  written in Python and, with `bfboinet_compatible = TRUE`, with the
  function of ‘bfboinet’, fed with the same random numbers.

See
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md).

## A drug alone and in a combination: the BOIN-MC design

The BOIN-MC design of Takeda and Kojima (2026) finds the optimal dose of
a drug A alone with BF-BOIN-ET, and then goes on in the same trial with
the combination with a drug B, in subtrials of the dose matrix that
start at that dose. At the end the OBD is a combination or a dose of
drug A alone. The first column of the matrices is drug A alone.

``` r

p_true <- cbind(B0 = c(0.01, 0.04, 0.11, 0.15, 0.30),
                B1 = c(0.05, 0.10, 0.15, 0.30, 0.45),
                B2 = c(0.07, 0.13, 0.30, 0.45, 0.55))
p_resp <- cbind(B0 = c(0.10, 0.20, 0.30, 0.40, 0.60),
                B1 = c(0.20, 0.30, 0.40, 0.60, 0.65),
                B2 = c(0.30, 0.40, 0.60, 0.65, 0.70))
oc <- sim_boin_mc(
  target = 0.30, target_resp = 0.25, p_true = p_true, p_resp = p_resp,
  n_cohort = 10, cohort_size = 3,
  window = 1, resp_window = 2, accrual_rate = 2,  # months
  n_trials = 10000
)
oc
```

The program published by the authors departs from the text of the
article in a few rules, listed in the help page. The defaults follow the
text, and `boinmc_compatible = TRUE` follows the program.

How the implementation is checked:

- `inst/reproduce/reproduce_TakedaKojima2026.R` compares the simulations
  with 38 supplementary tables of the article, with
  `boinmc_compatible = TRUE` and the settings of the program: 1,077 of
  the 1,088 cells lie within simulation error, and the other 11 are
  explained by combinations with equal estimates, which the program does
  not recognize as tied, and by its seeds, which end in a cycle.
- The simulated trials and the selection agree exactly with a separate
  implementation written in Python, fed with the same random numbers.

See
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md).

## Optimal biological dose from grades: gBOIN-ET and TITE-gBOIN-ET

The gBOIN-ET design of Takeda et al. (2022) is the BOIN-ET design for
toxicity and efficacy outcomes with several categories that each carry a
score: the mean scores at the current dose take the place of the DLT and
response rates. Its time-to-event version, TITE-gBOIN-ET (Takeda et al.,
2023), enrolls the next cohort while earlier patients are still
assessed, with effective numbers of patients as in TITE-BOIN-ET.

``` r

p_grade <- rbind(                      # grades 0 or 1, 2, 3 and 4
  c(0.83, 0.75, 0.62, 0.51, 0.34, 0.19),
  c(0.12, 0.15, 0.18, 0.19, 0.16, 0.11),
  c(0.04, 0.07, 0.11, 0.14, 0.15, 0.11),
  c(0.01, 0.03, 0.09, 0.16, 0.35, 0.59)
)
p_resp_grade <- rbind(                 # SD or PD, PR and CR
  c(0.90, 0.70, 0.50, 0.30, 0.25, 0.20),
  c(0.05, 0.20, 0.35, 0.20, 0.20, 0.20),
  c(0.05, 0.10, 0.15, 0.50, 0.55, 0.60)
)
oc <- sim_gboin_et(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
  p_grade = p_grade, p_resp_grade = p_resp_grade,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
  n_cohort = 10, cohort_size = 3, n_trials = 10000
)
oc

oc_tite <- sim_tite_gboin_et(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
  p_grade = p_grade, p_resp_grade = p_resp_grade,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
  n_cohort = 10, cohort_size = 3,
  window = 30, resp_window = 60, accrual_rate = 1 / 10,  # days
  n_trials = 10000
)
```

The rules follow
[`boinet::gboinet()`](https://rdrr.io/pkg/boinet/man/gboinet.html) and
[`boinet::tite.gboinet()`](https://rdrr.io/pkg/boinet/man/tite.gboinet.html),
with the two changes described above for BOIN-ET;
`boinet_compatible = TRUE` drops them. The selection of the optimal dose
of Takeda et al. (2022), the linear fractional polynomial among the
doses with at least six patients, is `est_method = "fp_linear"` with
`min_obd_sample = 6`. A dose is excluded for its efficacy by the rule of
‘boinet’ by default; the rule of Section 2.2 of the article is
`p_eli_resp = target_resp / 2` with `cutoff_eli_resp = 0.50` (see
[`?gboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_simulate.md)).

How the implementation is checked:

- `inst/reproduce/reproduce_Takeda2022.R` reproduces the 12 boundaries
  printed in Takeda et al. (2022) and sets the simulations beside its
  Table 1, with the category probabilities that the program of the
  authors draws, which are not those tabulated: 119 of the 130 cells lie
  within simulation error, four are explained by rules of that program,
  and 7 do not agree for a reason that was not found. With
  `boinet_compatible = TRUE`, all 156 values of
  `inst/validation/compare-with-gboinet.R` agree with
  [`boinet::gboinet()`](https://rdrr.io/pkg/boinet/man/gboinet.html)
  within simulation error.
- `inst/reproduce/reproduce_Takeda2023.R` sets the simulations of
  TITE-gBOIN-ET beside Table 1 and Tables S2 to S6 of Takeda et
  al. (2023). The R program of the authors, written again in C++,
  reproduces its published summaries exactly; it moves to a lower dose
  at random in a case in which the design keeps a single dose, and
  excludes doses with the effective numbers of patients, which the
  article and
  [`boinet::tite.gboinet()`](https://rdrr.io/pkg/boinet/man/tite.gboinet.html)
  do not. Of the 570 cells, 273 lie within simulation error and 297 are
  explained by these two points; against the program without them, all
  570 lie within simulation error. With `boinet_compatible = TRUE`, all
  168 values of `inst/validation/compare-with-tite-gboinet.R` agree with
  [`boinet::tite.gboinet()`](https://rdrr.io/pkg/boinet/man/tite.gboinet.html)
  within simulation error.
- The simulated trials agree exactly with separate implementations
  written in Python, fed with the same random numbers. With two
  categories scored 0 and 1 they are those of BOIN-ET and TITE-BOIN-ET.

See
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md).

## Optimal biological dose: the BOIN12 design

The BOIN12 design of Lin et al. (2020) scores each patient by a utility,
100 for a response without DLT, 0 for a DLT without response and two
values in between elicited from the clinicians (40 and 60 by default).
The next cohort goes to the dose, among the current one and its
neighbors, whose utility is most likely to exceed a benchmark, after the
BOIN boundaries have ruled out an escalation from a toxic dose. The
desirabilities can be tabulated for the protocol:

``` r

scores <- boin12_decision_table(target = 0.35, target_resp = 0.25)
scores
plot(scores)
```

Here `target` is the highest acceptable DLT rate and `target_resp` the
lowest acceptable response rate. The operating characteristics follow
the same pattern as the other designs:

``` r

oc <- sim_boin12(
  target = 0.35, target_resp = 0.25,
  p_true = c(0.05, 0.12, 0.27, 0.35, 0.50),
  p_resp = c(0.20, 0.35, 0.36, 0.37, 0.38),
  n_cohort = 12, cohort_size = 3, n_trials = 10000
)
oc
```

The table reproduces Table 3 of Lin et al. (2020) in all 166 cells
(`inst/reproduce/reproduce_Lin2020.R`), and
`inst/validation/compare-with-escalation.R` compares the operating
characteristics with the BOIN12 design of the ‘escalation’ package.

The time-to-event version, TITE-BOIN12 (Zhou et al., 2022), treats new
patients while the DLT or the response of earlier patients is still
pending, replacing each pending outcome by its expectation given the
time followed. The windows and the accrual rate are given in the same
unit of time:

``` r

oc <- sim_tite_boin12(
  target = 0.35, target_resp = 0.25,
  p_true = c(0.05, 0.12, 0.27, 0.35, 0.50),
  p_resp = c(0.20, 0.35, 0.36, 0.37, 0.38),
  n_cohort = 12, cohort_size = 3,
  window = 1.5, resp_window = 2, accrual_rate = 3,  # months
  n_trials = 10000
)
oc
```

`inst/reproduce/reproduce_Zhou2022.R` compares the desirabilities of
Table S.3 of the Supplement of Zhou et al. (2022) and the operating
characteristics of BOIN12 and TITE-BOIN12 in their Figure 3.

See
[`vignette("simFastBOIN-boin12")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin12.md)
for the rules, the arguments that give the rules of the simulations of
the articles, Comb-BOIN12 and TITE-Comb-BOIN12 for two drugs given
together, a comparison of BOIN, BOIN-ET and BOIN12 on the same
scenarios, and the results of these checks.

## Exposure and the optimal biological dose: PKBOIN-12 and TITE-PKBOIN-12

The PKBOIN-12 design of Sun and Tu (2025) adds a pharmacokinetic (PK)
value of each patient, such as the area under the concentration curve,
to BOIN12. The mean PK values at the doses let the trial move to a lower
dose that already reaches an adequate exposure, exclude doses with too
low an exposure, and limit the selection of the OBD to the doses from
the one closest to the target exposure up to the MTD. TITE-PKBOIN-12
does the same with the pending outcomes of TITE-BOIN12.

``` r

oc <- sim_pkboin12(
  target = 0.35, target_resp = 0.25,
  p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
  p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
  pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
  n_cohort = 15, cohort_size = 3, n_trials = 10000
)
oc
```

How the implementation is checked:

- `inst/reproduce/reproduce_Sun2025.R` compares BOIN12, PKBOIN-12,
  TITE-BOIN12 and TITE-PKBOIN-12 with Tables 1, 3 and 4 of the article:
  857 of the 881 cells agree and 24 are explained, most of them by the
  program of the authors in the two scenarios without an OBD. The
  program takes the lowest dose of the selection among the doses below
  the target exposure, and the article the closest of all the doses,
  which is the default here; the cells are compared with the rule of the
  program (`pk_min_rule = "closest_below"`).
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.

See
[`vignette("simFastBOIN-boin12")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin12.md).

## Optimal biological dose by a utility of the joint outcome: the U-BOIN design

The U-BOIN design of Zhou, Lee and Yuan (2019) runs the BOIN design
until a dose has 12 patients (`n_stage1`), and then treats each cohort
above the highest dose tried while the DLT rate observed there stays at
or below the escalation boundary, and otherwise at the admissible dose
with the largest posterior mean utility of the four outcomes of a
patient. The OBD is selected by the same utility at the end of the
trial. Here `tox_upper` is the highest acceptable DLT probability and
`resp_lower` the lowest acceptable response probability.

``` r

utilities <- uboin_utility_table(3, tox_upper = 0.30, resp_lower = 0.20)
utilities
plot(utilities)

oc <- sim_uboin(
  tox_upper = 0.30, resp_lower = 0.20,
  p_true = c(0.02, 0.15, 0.30, 0.45, 0.60),
  p_resp = c(0.20, 0.65, 0.65, 0.65, 0.65),
  n_cohort = 18, cohort_size = 3, resp_assoc = 0.2, n_trials = 10000
)
oc
```

The article gives neither the priors of its toxicity and futility rules
nor whether doses not yet tried can be assigned in stage II. Beta(1, 1)
priors and the tried doses only reproduce its simulations and are the
defaults; the decision tables of its supporting information are
reproduced with `prior_resp = c(0.05, 0.05)`. There is no reference
implementation.

How the implementation is checked:

- `inst/reproduce/reproduce_Zhou2019.R` sets the simulations beside
  Table 3 of Zhou, Lee and Yuan (2019) and Tables S8 and S9 of its
  supporting information: all 264 cells lie within simulation error,
  with the rates of Scenario 7 of Table S8 for Scenario 7 of Table 3 and
  with s1 = 12 for Table S8, with which the published results agree
  rather than with the printed rates and the s1 = 9 of the text. The
  boundaries and the utility tables of the article are reproduced, but
  for one misprinted boundary of Table 2, and the admissibility of
  Tables S4 to S6 with `prior_resp = c(0.05, 0.05)`.
- The simulated trials agree exactly with a separate implementation
  written in Python, fed with the same random numbers.

See
[`vignette("simFastBOIN-boin12")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin12.md).

## The next dose of a trial

For designs whose decisions do not fit in a table, a function takes the
data of the trial and returns the next dose with the reason. In the
designs with backfilling it also gives the dose of a patient who arrives
while the last cohort is assessed.

``` r

patients <- data.frame(
  dose      = c(1, 1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, NA, 2, 2, 2),       # NA: backfilled
  enter     = c(0, 10, 20, 41, 51, 61, 72),  # days
  tox_time  = c(NA, NA, NA, NA, NA, 75, NA),
  resp_time = c(NA, 30, NA, 60, NA, 80, NA)
)
nxt <- bf_boin_et_next(target = 0.30, target_resp = 0.25, patients = patients,
                       time = 90, n_doses = 5, window = 30)
nxt
plot(nxt)
```

The functions run the C++ code of the simulations, and their answers
were compared with every decision and every backfilled patient of
simulated trials in several settings per design. The only difference was
a dose that had been eliminated when a patient arrived who was not
enrolled, which the data of the patients do not show. See
[`vignette("simFastBOIN-next-dose")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md).

## The difference between two designs

Simulated operating characteristics have a Monte Carlo error, and the
difference between two designs has the errors of both. The potential
outcome simulation of Sweeting et al. (2025) treats the same patients in
both designs: every patient has a DLT at the doses whose DLT rate is
above a tolerance drawn beforehand. `paired = TRUE` does this in all
simulation functions but
[`sim_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_3p3.md),
also for the responses, the grades, the exposure and the arrival times,
and
[`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
gives the differences with their standard errors.

``` r

scenarios <- list(
  "MTD at dose 2" = c(0.15, 0.30, 0.45, 0.60, 0.75),
  "MTD at dose 4" = c(0.02, 0.06, 0.15, 0.30, 0.50)
)
settings <- list(target = 0.30, scenarios = scenarios, n_cohort = 10,
                 cohort_size = 3, n_trials = 2000, seed = 123,
                 paired = TRUE, keep_trials = TRUE)
difference <- oc_difference(
  BOIN = do.call(sim_boin_multi, settings),
  PoP = do.call(sim_pop_multi, settings),
  truth = oc_scenarios(scenarios, target = 0.30)
)
difference
plot(difference)
```

The column `Efficiency` says how many times as many trials independent
simulations would need for the same precision. The operating
characteristics of a single design have the same distribution with and
without pairing.

How the implementation is checked:

- The trials of every design agree, count by count, with the latent
  variables generated by a separate program in Python, and
  [`oc_difference()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md)
  with a separate calculation.
- Over 1,000 repeated simulations the standard errors agree with the
  variation of the differences.
- `inst/reproduce/reproduce_Sweeting2025.R` reproduces the 20 exact
  selection percentages of BOIN in Table 2 of the article. Its
  comparison of two variants of BOIN12 is shown for information, because
  the article uses the BOIN12 design of the ‘escalation’ package, which
  has other rules.

See
[`vignette("simFastBOIN-comparison")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-comparison.md).

## Simulation over random scenarios

The results of a comparison depend on the scenarios that somebody has
chosen. Averages over many random scenarios, in which every dose is the
correct one equally often, depend less on such a choice, although they
still depend on how the scenarios are generated.

``` r

scenarios <- random_tox_scenarios(n_scenarios = 10000, n_doses = 5,
                                  target = 0.30)
boin <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
                             n_cohort = 10, cohort_size = 3)
pop <- sim_random_scenarios(sim_pop, scenarios, target = 0.30,
                            n_cohort = 10, cohort_size = 3)
three <- sim_random_scenarios(oc_3p3, scenarios)
boin
comparison <- oc_compare(BOIN = boin, PoP = pop, "3+3" = three)
comparison
plot(comparison)
```

[`random_tox_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md)
has the pseudo-uniform algorithm of Clertant and O’Quigley (2017) and
the algorithm of Paoletti et al. (2004) in the form of Liu and Yuan
(2015).
[`random_tox_resp_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md)
follows Takeda et al. (2025), for designs that select an optimal
biological dose. For the designs with toxicity grades, pharmacokinetic
outcomes or two drugs,
[`sim_random_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md)
takes a list of scenarios.

How the implementation is checked:

- For every simulation function, the trials agree one by one with those
  of one call per scenario when both treat the same patients
  (`paired = TRUE`).
- The generated probabilities agree in distribution with separate
  programs in Python that follow the descriptions in the articles.
- `inst/reproduce/reproduce_Liu2015.R` reproduces 16 of the 18 averages
  of the BOIN design in Table 3 of Liu and Yuan (2015). The article does
  not give the means of its normal variates, which are chosen here to
  match its average step sizes; the two values that differ belong to the
  largest step size. `inst/reproduce/reproduce_Fu2025.R` reproduces all
  282 averages of Tables 2 and A2 of Fu, Zhou and Lee (2025).
- `inst/reproduce/reproduce_Takeda2025.R` does not reproduce the
  averages of Tables 3 and S8 of Takeda et al. (2025): 99 of the 108
  values differ. The values of the fixed scenarios of the article are
  reproduced.

See
[`vignette("simFastBOIN-random-scenarios")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-random-scenarios.md).

## Why the trials stop

[`boin_simulate()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md)
records a reason for every trial, and
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
reports the distribution in `stop_reason_percent`.

| Reason | Meaning |
|----|----|
| `lowest_dose_eliminated` | The lowest dose was eliminated for toxicity |
| `lowest_dose_too_toxic` | The `extrasafe` rule stopped the trial at the lowest dose |
| `n_earlystop` | Enough patients had accrued at the current dose |
| `max_sample_size` | The maximum number of patients was reached |
| `max_cohorts` | All planned cohorts were completed |

## Checking the agreement with the BOIN package yourself

``` r

reference <- BOIN::get.oc(
  target = 0.30, p.true = c(0.05, 0.15, 0.25, 0.45, 0.60),
  ncohort = 20, cohortsize = 3, n.earlystop = 18, ntrial = 10000, seed = 6
)

ours <- sim_boin(
  target = 0.30, p_true = c(0.05, 0.15, 0.25, 0.45, 0.60),
  n_cohort = 20, cohort_size = 3, n_earlystop = 18, n_trials = 10000, seed = 6
)

all.equal(unname(ours$sel_percent), reference$selpercent)
all.equal(unname(ours$n_pts_dose), reference$npatients)
all.equal(unname(ours$n_tox_dose), reference$ntox)
all.equal(ours$percent_no_mtd, reference$percentstop)
```

## Speed

The simulation engines are written in C++. Measured on one Windows
laptop with the settings and the numbers of trials of the comparisons in
`inst/validation/` and `inst/reproduce/`, the package ran the designs
that were timed with a reference implementation, in another R package or
in the code of their authors, between about 8 and 11,000 times faster
than the reference. For the setting of the previous section, 10,000
trials took 0.031 seconds with
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
and 8 seconds with
[`BOIN::get.oc()`](https://rdrr.io/pkg/BOIN/man/get.oc.html). The other
designs ran 10,000 trials in about a second or less, except Comb-BOIN12
and TITE-Comb-BOIN12, which take about 80 seconds with their default
logistic estimate of the response rates. The article [Computation
time](https://gosukehommaex.github.io/simFastBOIN/articles/simFastBOIN-speed.html)
gives the times of every design, and `inst/benchmark/benchmark.R`
measures them on your own machine.

## Comparing with the 3+3 design

The traditional 3+3 design is included as a comparator. Its operating
characteristics are obtained in closed form rather than by simulation,
so they carry no Monte Carlo error.

``` r

oc_3p3(p_true = c(0.30, 0.48, 0.67))

# The other definition of the MTD in common use
oc_3p3(p_true = c(0.30, 0.48, 0.67), mtd_rule = "expand")
```

[`sim_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_3p3.md)
simulates the same design and exists to confirm the closed form. The
result of either has the same component names as the result of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md),
so the two designs can be tabulated side by side.

[`decision_table_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/decision_table_3p3.md)
shows the rule itself, with
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods like
those of the BOIN decision table.
[`oc_compare()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
judges the 3+3 and BOIN designs against the true MTDs of
[`oc_scenarios()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md),
as shown in the section “Tables and figures” of
[`vignette("simFastBOIN-introduction")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-introduction.md).

``` r

decision_table_3p3(mtd_rule = "expand")
```

## Upgrading from version 1.3.2

Version 2.0.0 renames most functions, changes the argument order of
[`sim_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md)
and corrects several defects that affected numerical results.
Simulations run with the same seed will not reproduce the version 1.3.2
output. See
[NEWS.md](https://gosukehommaex.github.io/simFastBOIN/dev/NEWS.md) for
the full list and the mapping of old names to new ones.

## References

Liu, S. and Yuan, Y. (2015). Bayesian Optimal Interval Designs for Phase
I Clinical Trials. *Journal of the Royal Statistical Society: Series C*,
64, 507-523.

Yan, F., Zhang, L., Zhou, Y., Pan, H., Liu, S. and Yuan, Y. (2020).
BOIN: An R Package for Designing Single-Agent and Drug-Combination
Dose-Finding Trials Using Bayesian Optimal Interval Designs. *Journal of
Statistical Software*, 94(13), 1-32.

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior Predictive Design for
Phase I Clinical Trials. *Journal of the American Statistical
Association*, 120(552), 2646-2657.

Clertant, M. and O’Quigley, J. (2017). Semiparametric Dose Finding
Methods. *Journal of the Royal Statistical Society: Series B*, 79,
1487-1508.

Paoletti, X., O’Quigley, J. and Maccario, J. (2004). Design Efficiency
in Dose Finding Studies. *Computational Statistics and Data Analysis*,
45, 197-214.

Sweeting, M., Slade, D., Jackson, D. and Brock, K. (2025). Potential
Outcome Simulation for Efficient Head-to-Head Comparison of Adaptive
Dose-Finding Designs. *Biometrics*, 81(1), ujaf012.

Yuan, Y., Lin, R., Li, D., Nie, L. and Warren, K. E. (2018).
Time-to-Event Bayesian Optimal Interval Design to Accelerate Phase I
Trials. *Clinical Cancer Research*, 24(20), 4921-4930.

Lin, R. and Yuan, Y. (2020). Time-to-Event Model-Assisted Designs for
Dose-Finding Trials with Delayed Toxicity. *Biostatistics*, 21(4),
807-824.

Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal
Interval Design (BOIN). *Clinical Cancer Research*, 30(4), 673-679.

Chen, K., Chen, T.-Y., Zhang, Y., Lin, R. and Yuan, Y. (2025). Practical
Considerations for Using the TITE-BOIN Design to Handle Late-Onset
Toxicity or Fast Accrual in Phase I Trials. *Clinical Cancer Research*,
31(13), 2573-2580.

Chen, K., Zhao, Y., Takeda, K. and Yuan, Y. (2026). BE-BOIN: A Dose
Optimization Design Accommodating Backfill and Late-Onset Toxicity.
*Therapeutic Innovation and Regulatory Science*, 60(6), 1848-1860.

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless
Two-Stage Dose Optimization Design Integrating Backfill and Adaptive
Randomization. *Clinical Trials*, 22(4), 393-404.
<doi:10.1177/17407745251350596>.

Lin, R. and Yin, G. (2017). Bayesian Optimal Interval Design for Dose
Finding in Drug-Combination Trials. *Statistical Methods in Medical
Research*, 26(5), 2155-2167.

Kojima, M. and Takeda, K. (2026). Multi-Armed Bandits Backfill Bayesian
Optimal Interval Design. *Journal of Biopharmaceutical Statistics*,
36(6), 1699-1712.

Chen, Y., Zhou, H., Nakajima, K. and He, P. (2026). BOIN Designs for
Dose Escalation With Selected Dose Combinations in Oncology Phase I
Trials. arXiv:2605.04212.

Zhang, L. and Yuan, Y. (2016). A Practical Bayesian Design to Identify
the Maximum Tolerated Dose Contour for Drug Combination Trials.
*Statistics in Medicine*, 35(27), 4924-4936.

Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian Optimal
Interval Design for Dose Finding Based on Both Efficacy and Toxicity
Outcomes. *Pharmaceutical Statistics*, 17(4), 383-395.

Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET:
Time-to-event Bayesian optimal interval design to accelerate
dose-finding based on both efficacy and toxicity outcomes.
*Pharmaceutical Statistics*, 19, 335-349.

Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The Generalized
Bayesian Optimal Interval Design for Optimal Dose-Finding Accounting for
Ordinal Graded Efficacy and Toxicity in Early Clinical Trials.
*Biometrical Journal*, 64(7), 1178-1191.

Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
design to accelerate dose-finding accounting for ordinal graded efficacy
and toxicity outcomes. *Biometrical Journal*, 65(7), 2200265.

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A Backfill
Bayesian Optimal Interval Design Using Efficacy and Toxicity Outcomes
for Dose Optimization. *Pharmaceutical Statistics*, 24, e2470.

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating Historical
Information to Improve Dose Optimization Design With Toxicity and
Efficacy Endpoints: iBOIN-ET. *Pharmaceutical Statistics*, 22(3),
440-460.

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A Seamless
Two-Stage Phase I/II Trial Design With Backfill and Joint Monitoring for
Dose Optimization. *Pharmaceutical Statistics*, 25, e70092.

Xu, X., Hashimoto, A., Yimer, B. B. and Takeda, K. (2026). BOP2-FE:
Bayesian Optimal Phase II Design With Futility and Efficacy Stopping
Boundaries. *Journal of Biopharmaceutical Statistics*, 36(5), 1100-1117.

Takeda, K. and Kojima, M. (2026). A Seamless Dose-Optimization Design
for Monotherapy and Combination Therapy. *Statistical Methods in Medical
Research*, 35(12), 2597-2614. <doi:10.1177/09622802261488216>.

Yamaguchi, Y., Takeda, K. and Maruo, K. (2025). boinet: An R Package for
Bayesian Optimal Interval Design for Dose Finding Based on Both Efficacy
and Toxicity Outcomes. *The R Journal*, 17(2), 15-34.

Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
Optimal Interval Phase I/II Trial Design for Utility-Based Dose Finding
in Immunotherapy and Targeted Therapies. *JCO Precision Oncology*, 4,
1393-1402.

Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
(2022). TITE-BOIN12: A Bayesian Phase I/II Trial Design to Find the
Optimal Biological Dose with Late-Onset Toxicity and Efficacy.
*Statistics in Medicine*, 41(11), 1918-1931.

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian Optimal Interval Phase
I/II Design Incorporating Pharmacokinetics Outcomes to Find the Optimal
Biological Dose. *Pharmaceutical Statistics*, 24(2), e2444.

Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
Utility-Based Bayesian Optimal Interval Design for Dose Optimization in
Cancer Drug-Combination Trials. *Statistics in Biopharmaceutical
Research*, 17(2), 266-276.

Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
Bayesian Optimal Interval Design Considering Efficacy and Toxicity to
Identify the Optimal Dose Combinations. *Statistical Methods in Medical
Research*, 33(4), 716-727.

Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
Incorporating Historical Information to Improve Phase I Clinical Trials.
*Pharmaceutical Statistics*, 20, 1017-1034.

Mu, R., Yuan, Y., Xu, J., Mandrekar, S. J. and Yin, J. (2019). gBOIN: A
Unified Model-Assisted Phase I Trial Design Accounting for Toxicity
Grades, and Binary or Continuous End Points. *Journal of the Royal
Statistical Society: Series C*, 68, 289-308.

Zhou, Y., Lee, J. J. and Yuan, Y. (2019). A Utility-Based Bayesian
Optimal Interval (U-BOIN) Phase I/II Design to Identify the Optimal
Biological Dose for Targeted and Immune Therapies. *Statistics in
Medicine*, 38(28), S5299-S5316.

## License

MIT (c) Gosuke Homma
