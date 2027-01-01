# simFastBOIN: Fast Simulation of Bayesian Optimal Interval Designs

Tools for designing and evaluating phase I dose-finding trials that use
the Bayesian optimal interval (BOIN) design of Liu and Yuan (2015). The
simulation engine is written in C++ and reproduces the reference
implementation in the BOIN package exactly, including the order in which
random variates are consumed, so that results obtained with the same
seed agree to the last trial.

## Design tools

- [`boin_lambda`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_lambda.md):

  Escalation and de-escalation interval boundaries.

- [`boin_p_tox`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_p_tox.md):

  The toxic threshold giving a required de-escalation boundary.

- [`boin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md):

  Integer decision boundaries as a function of sample size.

- [`boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md):

  Decision table indexed by DLTs and patients, with print and plot
  methods.

- [`boin_stopping_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_stopping_table.md):

  Safety stopping boundary as a two-row table.

- [`iboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md):

  Boundaries of the iBOIN design, which brings prior information into
  the BOIN design, with print and plot methods.

- [`gboin_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md):

  Boundaries of the total toxicity score for the gBOIN design, which
  decides from toxicity grades, with print and plot methods.

- [`tite_boin_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md):

  Decision table of the time-to-event BOIN design, which treats new
  patients while earlier DLT data are pending, with print and plot
  methods.

## Simulation tools

- [`sim_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin.md):

  Operating characteristics for one scenario.

- [`sim_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_multi.md):

  Operating characteristics for several scenarios.

- [`boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_simulate.md):

  Raw trial data from the simulation engine.

- [`boin_isotonic`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_isotonic.md):

  Isotonic estimates of the DLT probability.

- [`boin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_select_mtd.md):

  MTD selection from completed trials.

- [`sim_tite_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin.md):

  Operating characteristics of the time-to-event BOIN design for one
  scenario, with trial duration and suspensions of accrual.

- [`sim_tite_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_multi.md):

  The same for several scenarios.

- [`tite_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_simulate.md):

  Raw trial data from the time-to-event BOIN engine, with patients
  arriving over time and DLTs observed late.

## Prior information (iBOIN) and toxicity grades (gBOIN)

- [`sim_iboin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin.md):

  Operating characteristics of the iBOIN design of Zhou et al. (2021)
  for one scenario.

- [`sim_iboin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_multi.md):

  The same for several scenarios.

- [`iboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_simulate.md):

  Raw trial data of iBOIN.

- [`iboin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_select_mtd.md):

  MTD selection with or without the prior information.

- [`sim_gboin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin.md):

  Operating characteristics of the gBOIN design of Mu et al. (2019) for
  one scenario of toxicity grades.

- [`sim_gboin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_multi.md):

  The same for several scenarios.

- [`gboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_simulate.md):

  Raw trial data from the gBOIN engine.

- [`gboin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_select_mtd.md):

  MTD selection from the total toxicity scores.

## Predictive Bayes factor (PoP)

- [`pop_cutoff`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_cutoff.md):

  Cutoffs of the predictive Bayes factor from the losses of wrong
  decisions.

- [`pop_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md):

  Decision boundaries of the PoP design of Fu, Zhou and Lee (2025) as a
  function of sample size.

- [`pop_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md):

  Decision table indexed by DLTs and patients, with print and plot
  methods.

- [`sim_pop`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop.md):

  Operating characteristics of the PoP design for one scenario.

- [`sim_pop_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pop_multi.md):

  The same for several scenarios.

- [`pop_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_simulate.md):

  Raw trial data from the PoP engine.

## Backfilling

- [`sim_bf_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin.md):

  Operating characteristics of the BOIN design with backfilling
  (BF-BOIN) for one scenario of DLT and response probabilities.

- [`sim_bf_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_multi.md):

  The same for several scenarios.

- [`bf_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_simulate.md):

  Raw trial data from the BF-BOIN engine, with backfilled patients and
  responses.

- [`sim_be_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin.md):

  Operating characteristics of BE-BOIN, which combines backfilling with
  the time-to-event BOIN design, for one scenario.

- [`sim_be_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_be_boin_multi.md):

  The same for several scenarios.

- [`be_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_simulate.md):

  Raw trial data from the BE-BOIN engine.

- [`sim_bard`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard.md):

  Operating characteristics of the BARD design of Zhao, Liu, Lin and
  Yuan (2025), which compares two doses in a second stage after BF-BOIN,
  for one scenario.

- [`sim_bard_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bard_multi.md):

  The same for several scenarios.

- [`bard_randomize`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md):

  Assignment probabilities of the next patient of the second stage, by
  minimization.

- [`bard_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_select_obd.md):

  OBD selection from the two doses of the second stage.

## Drug combinations

- [`sim_comb_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin.md):

  Operating characteristics of the BOIN drug-combination design of Lin
  and Yin (2017) for one matrix of DLT probabilities, or for selected
  combinations of it (the BOIN-CS and BOIN-CE designs of Chen, Zhou,
  Nakajima and He, 2026).

- [`sim_comb_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin_multi.md):

  The same for several matrices.

- [`comb_boin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_simulate.md):

  Raw trial data from the drug-combination engine.

- [`comb_boin_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_select_mtd.md):

  Selection of the MTD combination from completed trials.

- [`comb_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md):

  The combination for the next cohort of a trial in progress, with print
  and plot methods.

- [`sim_waterfall`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall.md):

  Operating characteristics of the waterfall design of Zhang and Yuan
  (2016), which finds the MTD contour, for one matrix of DLT
  probabilities.

- [`sim_waterfall_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_waterfall_multi.md):

  The same for several matrices.

- [`waterfall_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_simulate.md):

  Raw trial data from the waterfall engine.

- [`waterfall_select_mtd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_select_mtd.md):

  Selection of the MTD contour from completed trials.

## Optimal biological dose (BOIN-ET)

- [`boin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md):

  Boundaries of the BOIN-ET design of Takeda, Taguri and Morita (2018),
  which decides from both the DLT and the response, with print and plot
  methods.

- [`boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md):

  Decision table indexed by DLTs and responses, with print and plot
  methods.

- [`sim_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md):

  Operating characteristics of BOIN-ET for one scenario of DLT and
  response probabilities, with the selection of the optimal biological
  dose (OBD).

- [`sim_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md):

  The same for several scenarios.

- [`boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_simulate.md):

  Raw trial data from the BOIN-ET engine.

- [`boin_et_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md):

  Selection of the OBD from completed trials, with the estimators and
  selection rules of the 'boinet' package.

- [`sim_tite_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md):

  Operating characteristics of the time-to-event TITE-BOIN-ET design of
  Takeda, Morita and Taguri (2020).

- [`sim_tite_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et_multi.md):

  The same for several scenarios.

- [`tite_boin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_simulate.md):

  Raw trial data from the TITE-BOIN-ET engine.

- [`tite_boin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md):

  Decision table of TITE-BOIN-ET and TITE-gBOIN-ET by the effective
  number of patients, with print and plot methods.

- [`sim_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md):

  Operating characteristics of the backfill BF-BOIN-ET design of Takeda,
  Zhu and Hirakawa (2025).

- [`sim_bf_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et_multi.md):

  The same for several scenarios.

- [`sim_mab_boin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md):

  Operating characteristics of the MAB-BOIN design of Kojima and Takeda
  (2026), which chooses the backfill dose by a multi-armed bandit
  algorithm, for one scenario.

- [`sim_mab_boin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin_multi.md):

  The same for several scenarios.

- [`iboin_et_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md):

  Boundaries of the iBOIN-ET design of Zhao, Liu and Takeda (2023),
  which brings prior information into BOIN-ET, with print and plot
  methods.

- [`sim_iboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md):

  Operating characteristics of iBOIN-ET for one scenario.

- [`sim_iboin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et_multi.md):

  The same for several scenarios.

- [`iboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_simulate.md):

  Raw trial data of iBOIN-ET.

- [`two_stage_boundary`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md):

  Futility and efficacy boundaries of the second stage of the design of
  Takeda, Zhu, Yimer and Hirakawa (2026), with print and plot methods.

- [`sim_two_stage_bf_boin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md):

  Operating characteristics of that design, which compares two doses in
  a second stage after BF-BOIN-ET, for one scenario.

- [`sim_two_stage_bf_boin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et_multi.md):

  The same for several scenarios.

- [`sim_boin_mc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md):

  Operating characteristics of the BOIN-MC design of Takeda and Kojima
  (2026), which finds the OBD of a drug alone and then together with a
  second drug, for one scenario.

- [`sim_boin_mc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md):

  The same for several scenarios.

- [`boin_mc_next_subtrial`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md):

  The combinations of the next subtrial of a trial in progress, with
  print and plot methods.

- [`boin_mc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_select_obd.md):

  OBD selection from completed trials.

## Optimal biological dose from grades (gBOIN-ET and TITE-gBOIN-ET)

- [`gboin_et_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md):

  Limits of the total toxicity and efficacy scores by the number of
  patients, with print and plot methods.

- [`sim_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md):

  Operating characteristics of the gBOIN-ET design of Takeda, Morita and
  Taguri (2022) for one scenario of toxicity and efficacy categories.

- [`sim_gboin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et_multi.md):

  The same for several scenarios.

- [`gboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_simulate.md):

  Raw trial data from the gBOIN-ET engine.

- [`gboin_et_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_select_obd.md):

  OBD selection from the total scores.

- [`sim_tite_gboin_et`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md):

  Operating characteristics of the time-to-event TITE-gBOIN-ET design of
  Takeda et al. (2023).

- [`sim_tite_gboin_et_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et_multi.md):

  The same for several scenarios.

- [`tite_gboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_simulate.md):

  Raw trial data from the TITE-gBOIN-ET engine.

## Optimal biological dose (BOIN12 and TITE-BOIN12)

- [`boin12_decision_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md):

  Desirability scores of the BOIN12 design of Lin et al. (2020), indexed
  by patients, DLTs and responses, with print and plot methods.

- [`sim_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12.md):

  Operating characteristics of BOIN12 for one scenario of DLT and
  response probabilities, with the selection of the OBD.

- [`sim_boin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin12_multi.md):

  The same for several scenarios.

- [`boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_simulate.md):

  Raw trial data from the BOIN12 engine.

- [`boin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_select_obd.md):

  OBD selection from completed trials.

- [`sim_tite_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12.md):

  Operating characteristics of the time-to-event TITE-BOIN12 design of
  Zhou et al. (2022).

- [`sim_tite_boin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin12_multi.md):

  The same for several scenarios.

- [`tite_boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_simulate.md):

  Raw trial data from the TITE-BOIN12 engine.

## Optimal biological dose (PKBOIN-12 and TITE-PKBOIN-12)

- [`sim_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12.md):

  Operating characteristics of the PKBOIN-12 design of Sun and Tu
  (2025), which adds pharmacokinetic outcomes to BOIN12, for one
  scenario.

- [`sim_pkboin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_pkboin12_multi.md):

  The same for several scenarios.

- [`pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_simulate.md):

  Raw trial data from the PKBOIN-12 engine.

- [`sim_tite_pkboin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12.md):

  Operating characteristics of the time-to-event TITE-PKBOIN-12 design.

- [`sim_tite_pkboin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_pkboin12_multi.md):

  The same for several scenarios.

- [`tite_pkboin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_simulate.md):

  Raw trial data from the TITE-PKBOIN-12 engine.

- [`pkboin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_select_obd.md):

  OBD selection from completed trials.

## Optimal biological dose (U-BOIN)

- [`uboin_utility_table`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_utility_table.md):

  Posterior mean utility and admissibility of a dose for every outcome
  of its patients, the decision tables of the U-BOIN design of Zhou, Lee
  and Yuan (2019), with a plot method.

- [`sim_uboin`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin.md):

  Operating characteristics of U-BOIN for one scenario of DLT and
  response probabilities, with the selection of the OBD.

- [`sim_uboin_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_uboin_multi.md):

  The same for several scenarios.

- [`uboin_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_simulate.md):

  Raw trial data from the U-BOIN engine.

- [`uboin_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_select_obd.md):

  OBD selection from completed trials.

## Optimal dose combinations (Comb-BOIN12 and BOIN-ETC)

- [`sim_comb_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12.md):

  Operating characteristics of the Comb-BOIN12 design of Lu et
  al. (2025) for one scenario of two matrices, with the selection of the
  OBD combination.

- [`sim_comb_boin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_comb_boin12_multi.md):

  The same for several scenarios.

- [`comb_boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_simulate.md):

  Raw trial data from the Comb-BOIN12 engine.

- [`comb_boin12_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_select_obd.md):

  OBD combination selection from completed trials.

- [`sim_tite_comb_boin12`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12.md):

  Operating characteristics of the time-to-event TITE-Comb-BOIN12
  design.

- [`sim_tite_comb_boin12_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_comb_boin12_multi.md):

  The same for several scenarios.

- [`tite_comb_boin12_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_simulate.md):

  Raw trial data from the TITE-Comb-BOIN12 engine.

- [`sim_boin_etc`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md):

  Operating characteristics of the BOIN-ETC designs of Kakizume et
  al. (2024) for one scenario of two matrices.

- [`sim_boin_etc_multi`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc_multi.md):

  The same for several scenarios.

- [`boin_etc_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_simulate.md):

  Raw trial data from the BOIN-ETC engine.

- [`boin_etc_select_obd`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_select_obd.md):

  Selection of the optimal dose combination from completed trials.

## The next dose of a trial

- [`bf_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md):

  The next dose, or the dose of a backfilled patient, of a BF-BOIN trial
  in progress, and of the first stage of BARD. This and the other
  functions of the section have print and plot methods.

- [`be_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_next.md):

  The same for BE-BOIN.

- [`gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md):

  The next dose of a gBOIN-ET trial, from the total scores.

- [`tite_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md):

  The next dose of a TITE-BOIN-ET trial, from the entry and event times
  of the patients.

- [`tite_gboin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md):

  The same for TITE-gBOIN-ET.

- [`bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md):

  The next dose, or the dose of a backfilled patient, of a BF-BOIN-ET
  trial.

- [`mab_boin_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md):

  The same for MAB-BOIN.

- [`two_stage_bf_boin_et_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md):

  The same for the first stage of the two-stage design, and the doses of
  its second stage.

- [`tite_boin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_next.md):

  The next dose of a TITE-BOIN12 trial.

- [`pkboin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_next.md):

  The same for PKBOIN-12.

- [`tite_pkboin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_next.md):

  The same for TITE-PKBOIN-12.

- [`comb_boin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_next.md):

  The next combination of a Comb-BOIN12 trial.

- [`tite_comb_boin12_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_next.md):

  The same for TITE-Comb-BOIN12.

- [`boin_etc_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_next.md):

  The next combination of a BOIN-ETC trial.

- [`waterfall_next`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_next.md):

  The next combination of a waterfall trial.

## The 3+3 design

- [`oc_3p3`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_3p3.md):

  Operating characteristics of the traditional 3+3 design, in closed
  form.

- [`sim_3p3`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_3p3.md):

  The same design by simulation, as a check on the closed form.

- [`decision_table_3p3`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/decision_table_3p3.md):

  Decision table of the 3+3 design, with print and plot methods.

## Tables and figures

- [`oc_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_scenarios.md):

  True scenarios with the utilities and the true MTDs and OBDs, with
  print and plot methods.

- [`oc_results`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_results.md):

  Results of several designs in one long table, with print and plot
  methods.

- [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md):

  Several designs judged against the true doses, with print and plot
  methods.

- [`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md):

  Differences between designs with their Monte Carlo errors, for designs
  simulated on the same patients (`paired = TRUE`, Sweeting et
  al., 2025) or on independent ones, with print and plot methods.

## Simulation over random scenarios

- [`random_tox_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_scenarios.md):

  Many scenarios of DLT probabilities, generated at random, with print
  and plot methods.

- [`random_tox_resp_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/random_tox_resp_scenarios.md):

  The same for DLT and response probabilities.

- [`sim_random_scenarios`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_random_scenarios.md):

  Operating characteristics of any design of the package over many
  scenarios in one call, with print and plot methods; several results go
  to
  [`oc_compare`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_compare.md)
  and
  [`oc_difference`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/oc_difference.md).

## References

Liu S. and Yuan, Y. (2015). Bayesian Optimal Interval Designs for Phase
I Clinical Trials. Journal of the Royal Statistical Society: Series C,
64, 507-523.

Yan, F., Zhang, L., Zhou, Y., Pan, H., Liu, S. and Yuan, Y. (2020).
BOIN: An R Package for Designing Single-Agent and Drug-Combination
Dose-Finding Trials Using Bayesian Optimal Interval Designs. Journal of
Statistical Software, 94(13), 1-32.

Yuan, Y., Lin, R., Li, D., Nie, L. and Warren, K. E. (2018).
Time-to-Event Bayesian Optimal Interval Design to Accelerate Phase I
Trials. Clinical Cancer Research, 24(20), 4921-4930.

Lin, R. and Yuan, Y. (2020). Time-to-Event Model-Assisted Designs for
Dose-Finding Trials with Delayed Toxicity. Biostatistics, 21(4),
807-824.

Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
Incorporating historical information to improve phase I clinical trials.
Pharmaceutical Statistics, 20, 1017-1034.
[doi:10.1002/pst.2121](https://doi.org/10.1002/pst.2121)

Mu, R., Yuan, Y., Xu, J., Mandrekar, S. J. and Yin, J. (2019). gBOIN: a
unified model-assisted phase I trial design accounting for toxicity
grades, and binary or continuous end points. Journal of the Royal
Statistical Society: Series C, 68, 289-308.
[doi:10.1111/rssc.12263](https://doi.org/10.1111/rssc.12263)

Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
phase I clinical trials. Journal of the American Statistical
Association, 120, 2646-2657.
[doi:10.1080/01621459.2025.2484044](https://doi.org/10.1080/01621459.2025.2484044)

Sweeting, M., Slade, D., Jackson, D. and Brock, K. (2025). Potential
outcome simulation for efficient head-to-head comparison of adaptive
dose-finding designs. Biometrics, 81, ujaf012.
[doi:10.1093/biomtc/ujaf012](https://doi.org/10.1093/biomtc/ujaf012)

Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal
Interval Design (BOIN). Clinical Cancer Research, 30(4), 673-679.

Chen, K., Zhao, Y., Takeda, K. and Yuan, Y. (2026). BE-BOIN: A Dose
Optimization Design Accommodating Backfill and Late-Onset Toxicity.
Therapeutic Innovation and Regulatory Science, 60(6), 1848-1860.
[doi:10.1007/s43441-026-00994-0](https://doi.org/10.1007/s43441-026-00994-0)

Lin, R. and Yin, G. (2017). Bayesian Optimal Interval Design for Dose
Finding in Drug-Combination Trials. Statistical Methods in Medical
Research, 26(5), 2155-2167.

Zhang, L. and Yuan, Y. (2016). A Practical Bayesian Design to Identify
the Maximum Tolerated Dose Contour for Drug Combination Trials.
Statistics in Medicine, 35(27), 4924-4936.
[doi:10.1002/sim.7095](https://doi.org/10.1002/sim.7095)

Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian optimal
interval design for dose finding based on both efficacy and toxicity
outcomes. Pharmaceutical Statistics, 17(4), 383-395.
[doi:10.1002/pst.1864](https://doi.org/10.1002/pst.1864)

Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET:
Time-to-event Bayesian optimal interval design to accelerate
dose-finding based on both efficacy and toxicity outcomes.
Pharmaceutical Statistics, 19, 335-349.
[doi:10.1002/pst.1995](https://doi.org/10.1002/pst.1995)

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. Pharmaceutical Statistics, 24, e2470.
[doi:10.1002/pst.2470](https://doi.org/10.1002/pst.2470)

Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
optimal interval design. Journal of Biopharmaceutical Statistics, 36(6),
1699-1712.
[doi:10.1080/10543406.2025.2602463](https://doi.org/10.1080/10543406.2025.2602463)

Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
Bayesian optimal interval design for optimal dose-finding accounting for
ordinal graded efficacy and toxicity in early clinical trials.
Biometrical Journal, 64(7), 1178-1191.
[doi:10.1002/bimj.202100263](https://doi.org/10.1002/bimj.202100263)

Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
design to accelerate dose-finding accounting for ordinal graded efficacy
and toxicity outcomes. Biometrical Journal, 65(7), 2200265.
[doi:10.1002/bimj.202200265](https://doi.org/10.1002/bimj.202200265)

Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
Bayesian optimal interval design considering efficacy and toxicity to
identify the optimal dose combinations. Statistical Methods in Medical
Research, 33(4), 716-727.
[doi:10.1177/09622802241236936](https://doi.org/10.1177/09622802241236936)

Chen, Y., Zhou, H., Nakajima, K. and He, P. (2026). BOIN Designs for
Dose Escalation With Selected Dose Combinations in Oncology Phase I
Trials. arXiv.
[doi:10.48550/arXiv.2605.04212](https://doi.org/10.48550/arXiv.2605.04212)

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
information to improve dose optimization design with toxicity and
efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
[doi:10.1002/pst.2281](https://doi.org/10.1002/pst.2281)

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
two-stage phase I/II trial design with backfill and joint monitoring for
dose optimization. Pharmaceutical Statistics, 25, e70092.
[doi:10.1002/pst.70092](https://doi.org/10.1002/pst.70092)

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. Statistical Methods in Medical
Research, 35(12), 2597-2614.
[doi:10.1177/09622802261488216](https://doi.org/10.1177/09622802261488216)

Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A seamless
two-stage dose optimization design integrating backfill and adaptive
randomization. Clinical Trials, 22(4), 393-404.
[doi:10.1177/17407745251350596](https://doi.org/10.1177/17407745251350596)

Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
optimal interval phase I/II trial design for utility-based dose finding
in immunotherapy and targeted therapies. JCO Precision Oncology, 4,
1393-1402.
[doi:10.1200/PO.20.00257](https://doi.org/10.1200/PO.20.00257)

Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
utility-based Bayesian optimal interval design for dose optimization in
cancer drug-combination trials. Statistics in Biopharmaceutical
Research, 17(2), 266-276.
[doi:10.1080/19466315.2024.2370403](https://doi.org/10.1080/19466315.2024.2370403)

Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
(2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
optimal biological dose with late-onset toxicity and efficacy.
Statistics in Medicine, 41(11), 1918-1931.
[doi:10.1002/sim.9337](https://doi.org/10.1002/sim.9337)

Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
I/II design incorporating pharmacokinetics outcomes to find the optimal
biological dose. Pharmaceutical Statistics, 24(2), e2444.
[doi:10.1002/pst.2444](https://doi.org/10.1002/pst.2444)

Zhou, Y., Lee, J. J. and Yuan, Y. (2019). A utility-based Bayesian
optimal interval (U-BOIN) phase I/II design to identify the optimal
biological dose for targeted and immune therapies. Statistics in
Medicine, 38(28), S5299-S5316.
[doi:10.1002/sim.8361](https://doi.org/10.1002/sim.8361)

## See also

Useful links:

- <https://gosukehommaex.github.io/simFastBOIN/>

- <https://github.com/gosukehommaEX/simFastBOIN>

- Report bugs at <https://github.com/gosukehommaEX/simFastBOIN/issues>

## Author

**Maintainer**: Gosuke Homma <my.name.is.gosuke@gmail.com>
([ORCID](https://orcid.org/0000-0002-6854-5627))

Authors:

- Gosuke Homma <my.name.is.gosuke@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-6854-5627))
