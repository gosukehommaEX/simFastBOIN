#' simFastBOIN: Fast Simulation of Bayesian Optimal Interval Designs
#'
#' @description
#'   Tools for designing and evaluating phase I dose-finding trials that use the
#'   Bayesian optimal interval (BOIN) design of Liu and Yuan (2015). The
#'   simulation engine is written in C++ and reproduces the reference
#'   implementation in the \pkg{BOIN} package exactly, including the order in
#'   which random variates are consumed, so that results obtained with the same
#'   seed agree to the last trial.
#'
#' @section Design tools:
#'   \describe{
#'     \item{\code{\link{boin_lambda}}}{Escalation and de-escalation interval boundaries.}
#'     \item{\code{\link{boin_p_tox}}}{The toxic threshold giving a required de-escalation boundary.}
#'     \item{\code{\link{boin_boundary}}}{Integer decision boundaries as a function of sample size.}
#'     \item{\code{\link{boin_decision_table}}}{Decision table indexed by DLTs and patients, with print and plot methods.}
#'     \item{\code{\link{boin_stopping_table}}}{Safety stopping boundary as a two-row table.}
#'     \item{\code{\link{iboin_boundary}}}{Boundaries of the iBOIN design, which brings prior information into the BOIN design, with print and plot methods.}
#'     \item{\code{\link{gboin_boundary}}}{Boundaries of the total toxicity score for the gBOIN design, which decides from toxicity grades, with print and plot methods.}
#'     \item{\code{\link{tite_boin_decision_table}}}{Decision table of the time-to-event BOIN design, which treats new patients while earlier DLT data are pending, with print and plot methods.}
#'   }
#'
#' @section Simulation tools:
#'   \describe{
#'     \item{\code{\link{sim_boin}}}{Operating characteristics for one scenario.}
#'     \item{\code{\link{sim_boin_multi}}}{Operating characteristics for several scenarios.}
#'     \item{\code{\link{boin_simulate}}}{Raw trial data from the simulation engine.}
#'     \item{\code{\link{boin_isotonic}}}{Isotonic estimates of the DLT probability.}
#'     \item{\code{\link{boin_select_mtd}}}{MTD selection from completed trials.}
#'     \item{\code{\link{sim_tite_boin}}}{Operating characteristics of the time-to-event BOIN design for one scenario, with trial duration and suspensions of accrual.}
#'     \item{\code{\link{sim_tite_boin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{tite_boin_simulate}}}{Raw trial data from the time-to-event BOIN engine, with patients arriving over time and DLTs observed late.}
#'   }
#'
#' @section Prior information (iBOIN) and toxicity grades (gBOIN):
#'   \describe{
#'     \item{\code{\link{sim_iboin}}}{Operating characteristics of the iBOIN design of Zhou et al. (2021) for one scenario.}
#'     \item{\code{\link{sim_iboin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{iboin_simulate}}}{Raw trial data of iBOIN.}
#'     \item{\code{\link{iboin_select_mtd}}}{MTD selection with or without the prior information.}
#'     \item{\code{\link{sim_gboin}}}{Operating characteristics of the gBOIN design of Mu et al. (2019) for one scenario of toxicity grades.}
#'     \item{\code{\link{sim_gboin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{gboin_simulate}}}{Raw trial data from the gBOIN engine.}
#'     \item{\code{\link{gboin_select_mtd}}}{MTD selection from the total toxicity scores.}
#'   }
#'
#' @section Predictive Bayes factor (PoP):
#'   \describe{
#'     \item{\code{\link{pop_cutoff}}}{Cutoffs of the predictive Bayes factor from the losses of wrong decisions.}
#'     \item{\code{\link{pop_boundary}}}{Decision boundaries of the PoP design of Fu, Zhou and Lee (2025) as a function of sample size.}
#'     \item{\code{\link{pop_decision_table}}}{Decision table indexed by DLTs and patients, with print and plot methods.}
#'     \item{\code{\link{sim_pop}}}{Operating characteristics of the PoP design for one scenario.}
#'     \item{\code{\link{sim_pop_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{pop_simulate}}}{Raw trial data from the PoP engine.}
#'   }
#'
#' @section Backfilling:
#'   \describe{
#'     \item{\code{\link{sim_bf_boin}}}{Operating characteristics of the BOIN design with backfilling (BF-BOIN) for one scenario of DLT and response probabilities.}
#'     \item{\code{\link{sim_bf_boin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{bf_boin_simulate}}}{Raw trial data from the BF-BOIN engine, with backfilled patients and responses.}
#'     \item{\code{\link{sim_be_boin}}}{Operating characteristics of BE-BOIN, which combines backfilling with the time-to-event BOIN design, for one scenario.}
#'     \item{\code{\link{sim_be_boin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{be_boin_simulate}}}{Raw trial data from the BE-BOIN engine.}
#'     \item{\code{\link{sim_bard}}}{Operating characteristics of the BARD design of Zhao, Liu, Lin and Yuan (2025), which compares two doses in a second stage after BF-BOIN, for one scenario.}
#'     \item{\code{\link{sim_bard_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{bard_randomize}}}{Assignment probabilities of the next patient of the second stage, by minimization.}
#'     \item{\code{\link{bard_select_obd}}}{OBD selection from the two doses of the second stage.}
#'   }
#'
#' @section Drug combinations:
#'   \describe{
#'     \item{\code{\link{sim_comb_boin}}}{Operating characteristics of the BOIN drug-combination design of Lin and Yin (2017) for one matrix of DLT probabilities, or for selected combinations of it (the BOIN-CS and BOIN-CE designs of Chen, Zhou, Nakajima and He, 2026).}
#'     \item{\code{\link{sim_comb_boin_multi}}}{The same for several matrices.}
#'     \item{\code{\link{comb_boin_simulate}}}{Raw trial data from the drug-combination engine.}
#'     \item{\code{\link{comb_boin_select_mtd}}}{Selection of the MTD combination from completed trials.}
#'     \item{\code{\link{comb_boin_next}}}{The combination for the next cohort of a trial in progress, with print and plot methods.}
#'     \item{\code{\link{sim_waterfall}}}{Operating characteristics of the waterfall design of Zhang and Yuan (2016), which finds the MTD contour, for one matrix of DLT probabilities.}
#'     \item{\code{\link{sim_waterfall_multi}}}{The same for several matrices.}
#'     \item{\code{\link{waterfall_simulate}}}{Raw trial data from the waterfall engine.}
#'     \item{\code{\link{waterfall_select_mtd}}}{Selection of the MTD contour from completed trials.}
#'   }
#'
#' @section Optimal biological dose (BOIN-ET):
#'   \describe{
#'     \item{\code{\link{boin_et_boundary}}}{Boundaries of the BOIN-ET design of Takeda, Taguri and Morita (2018), which decides from both the DLT and the response, with print and plot methods.}
#'     \item{\code{\link{boin_et_decision_table}}}{Decision table indexed by DLTs and responses, with print and plot methods.}
#'     \item{\code{\link{sim_boin_et}}}{Operating characteristics of BOIN-ET for one scenario of DLT and response probabilities, with the selection of the optimal biological dose (OBD).}
#'     \item{\code{\link{sim_boin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{boin_et_simulate}}}{Raw trial data from the BOIN-ET engine.}
#'     \item{\code{\link{boin_et_select_obd}}}{Selection of the OBD from completed trials, with the estimators and selection rules of the 'boinet' package.}
#'     \item{\code{\link{sim_tite_boin_et}}}{Operating characteristics of the time-to-event TITE-BOIN-ET design of Takeda, Morita and Taguri (2020).}
#'     \item{\code{\link{sim_tite_boin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{tite_boin_et_simulate}}}{Raw trial data from the TITE-BOIN-ET engine.}
#'     \item{\code{\link{tite_boin_et_decision_table}}}{Decision table of TITE-BOIN-ET and TITE-gBOIN-ET by the effective number of patients, with print and plot methods.}
#'     \item{\code{\link{sim_bf_boin_et}}}{Operating characteristics of the backfill BF-BOIN-ET design of Takeda, Zhu and Hirakawa (2025).}
#'     \item{\code{\link{sim_bf_boin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{sim_mab_boin}}}{Operating characteristics of the MAB-BOIN design of Kojima and Takeda (2026), which chooses the backfill dose by a multi-armed bandit algorithm, for one scenario.}
#'     \item{\code{\link{sim_mab_boin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{iboin_et_boundary}}}{Boundaries of the iBOIN-ET design of Zhao, Liu and Takeda (2023), which brings prior information into BOIN-ET, with print and plot methods.}
#'     \item{\code{\link{sim_iboin_et}}}{Operating characteristics of iBOIN-ET for one scenario.}
#'     \item{\code{\link{sim_iboin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{iboin_et_simulate}}}{Raw trial data of iBOIN-ET.}
#'     \item{\code{\link{two_stage_boundary}}}{Futility and efficacy boundaries of the second stage of the design of Takeda, Zhu, Yimer and Hirakawa (2026), with print and plot methods.}
#'     \item{\code{\link{sim_two_stage_bf_boin_et}}}{Operating characteristics of that design, which compares two doses in a second stage after BF-BOIN-ET, for one scenario.}
#'     \item{\code{\link{sim_two_stage_bf_boin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{sim_boin_mc}}}{Operating characteristics of the BOIN-MC design of Takeda and Kojima (2026), which finds the OBD of a drug alone and then together with a second drug, for one scenario.}
#'     \item{\code{\link{sim_boin_mc_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{boin_mc_next_subtrial}}}{The combinations of the next subtrial of a trial in progress, with print and plot methods.}
#'     \item{\code{\link{boin_mc_select_obd}}}{OBD selection from completed trials.}
#'   }
#'
#' @section Optimal biological dose from grades (gBOIN-ET and TITE-gBOIN-ET):
#'   \describe{
#'     \item{\code{\link{gboin_et_decision_table}}}{Limits of the total toxicity and efficacy scores by the number of patients, with print and plot methods.}
#'     \item{\code{\link{sim_gboin_et}}}{Operating characteristics of the gBOIN-ET design of Takeda, Morita and Taguri (2022) for one scenario of toxicity and efficacy categories.}
#'     \item{\code{\link{sim_gboin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{gboin_et_simulate}}}{Raw trial data from the gBOIN-ET engine.}
#'     \item{\code{\link{gboin_et_select_obd}}}{OBD selection from the total scores.}
#'     \item{\code{\link{sim_tite_gboin_et}}}{Operating characteristics of the time-to-event TITE-gBOIN-ET design of Takeda et al. (2023).}
#'     \item{\code{\link{sim_tite_gboin_et_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{tite_gboin_et_simulate}}}{Raw trial data from the TITE-gBOIN-ET engine.}
#'   }
#'
#' @section Optimal biological dose (BOIN12 and TITE-BOIN12):
#'   \describe{
#'     \item{\code{\link{boin12_decision_table}}}{Desirability scores of the BOIN12 design of Lin et al. (2020), indexed by patients, DLTs and responses, with print and plot methods.}
#'     \item{\code{\link{sim_boin12}}}{Operating characteristics of BOIN12 for one scenario of DLT and response probabilities, with the selection of the OBD.}
#'     \item{\code{\link{sim_boin12_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{boin12_simulate}}}{Raw trial data from the BOIN12 engine.}
#'     \item{\code{\link{boin12_select_obd}}}{OBD selection from completed trials.}
#'     \item{\code{\link{sim_tite_boin12}}}{Operating characteristics of the time-to-event TITE-BOIN12 design of Zhou et al. (2022).}
#'     \item{\code{\link{sim_tite_boin12_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{tite_boin12_simulate}}}{Raw trial data from the TITE-BOIN12 engine.}
#'   }
#'
#' @section Optimal biological dose (PKBOIN-12 and TITE-PKBOIN-12):
#'   \describe{
#'     \item{\code{\link{sim_pkboin12}}}{Operating characteristics of the PKBOIN-12 design of Sun and Tu (2025), which adds pharmacokinetic outcomes to BOIN12, for one scenario.}
#'     \item{\code{\link{sim_pkboin12_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{pkboin12_simulate}}}{Raw trial data from the PKBOIN-12 engine.}
#'     \item{\code{\link{sim_tite_pkboin12}}}{Operating characteristics of the time-to-event TITE-PKBOIN-12 design.}
#'     \item{\code{\link{sim_tite_pkboin12_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{tite_pkboin12_simulate}}}{Raw trial data from the TITE-PKBOIN-12 engine.}
#'     \item{\code{\link{pkboin12_select_obd}}}{OBD selection from completed trials.}
#'   }
#'
#' @section Optimal biological dose (U-BOIN):
#'   \describe{
#'     \item{\code{\link{uboin_utility_table}}}{Posterior mean utility and admissibility of a dose for every outcome of its patients, the decision tables of the U-BOIN design of Zhou, Lee and Yuan (2019), with a plot method.}
#'     \item{\code{\link{sim_uboin}}}{Operating characteristics of U-BOIN for one scenario of DLT and response probabilities, with the selection of the OBD.}
#'     \item{\code{\link{sim_uboin_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{uboin_simulate}}}{Raw trial data from the U-BOIN engine.}
#'     \item{\code{\link{uboin_select_obd}}}{OBD selection from completed trials.}
#'   }
#'
#' @section Optimal dose combinations (Comb-BOIN12 and BOIN-ETC):
#'   \describe{
#'     \item{\code{\link{sim_comb_boin12}}}{Operating characteristics of the Comb-BOIN12 design of Lu et al. (2025) for one scenario of two matrices, with the selection of the OBD combination.}
#'     \item{\code{\link{sim_comb_boin12_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{comb_boin12_simulate}}}{Raw trial data from the Comb-BOIN12 engine.}
#'     \item{\code{\link{comb_boin12_select_obd}}}{OBD combination selection from completed trials.}
#'     \item{\code{\link{sim_tite_comb_boin12}}}{Operating characteristics of the time-to-event TITE-Comb-BOIN12 design.}
#'     \item{\code{\link{sim_tite_comb_boin12_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{tite_comb_boin12_simulate}}}{Raw trial data from the TITE-Comb-BOIN12 engine.}
#'     \item{\code{\link{sim_boin_etc}}}{Operating characteristics of the BOIN-ETC designs of Kakizume et al. (2024) for one scenario of two matrices.}
#'     \item{\code{\link{sim_boin_etc_multi}}}{The same for several scenarios.}
#'     \item{\code{\link{boin_etc_simulate}}}{Raw trial data from the BOIN-ETC engine.}
#'     \item{\code{\link{boin_etc_select_obd}}}{Selection of the optimal dose combination from completed trials.}
#'   }
#'
#' @section The next dose of a trial:
#'   \describe{
#'     \item{\code{\link{bf_boin_next}}}{The next dose, or the dose of a backfilled patient, of a BF-BOIN trial in progress, and of the first stage of BARD. This and the other functions of the section have print and plot methods.}
#'     \item{\code{\link{be_boin_next}}}{The same for BE-BOIN.}
#'     \item{\code{\link{gboin_et_next}}}{The next dose of a gBOIN-ET trial, from the total scores.}
#'     \item{\code{\link{tite_boin_et_next}}}{The next dose of a TITE-BOIN-ET trial, from the entry and event times of the patients.}
#'     \item{\code{\link{tite_gboin_et_next}}}{The same for TITE-gBOIN-ET.}
#'     \item{\code{\link{bf_boin_et_next}}}{The next dose, or the dose of a backfilled patient, of a BF-BOIN-ET trial.}
#'     \item{\code{\link{mab_boin_next}}}{The same for MAB-BOIN.}
#'     \item{\code{\link{two_stage_bf_boin_et_next}}}{The same for the first stage of the two-stage design, and the doses of its second stage.}
#'     \item{\code{\link{tite_boin12_next}}}{The next dose of a TITE-BOIN12 trial.}
#'     \item{\code{\link{pkboin12_next}}}{The same for PKBOIN-12.}
#'     \item{\code{\link{tite_pkboin12_next}}}{The same for TITE-PKBOIN-12.}
#'     \item{\code{\link{comb_boin12_next}}}{The next combination of a Comb-BOIN12 trial.}
#'     \item{\code{\link{tite_comb_boin12_next}}}{The same for TITE-Comb-BOIN12.}
#'     \item{\code{\link{boin_etc_next}}}{The next combination of a BOIN-ETC trial.}
#'     \item{\code{\link{waterfall_next}}}{The next combination of a waterfall trial.}
#'   }
#'
#' @section The 3+3 design:
#'   \describe{
#'     \item{\code{\link{oc_3p3}}}{Operating characteristics of the traditional 3+3 design, in closed form.}
#'     \item{\code{\link{sim_3p3}}}{The same design by simulation, as a check on the closed form.}
#'     \item{\code{\link{decision_table_3p3}}}{Decision table of the 3+3 design, with print and plot methods.}
#'   }
#'
#' @section Tables and figures:
#'   \describe{
#'     \item{\code{\link{oc_scenarios}}}{True scenarios with the utilities and the true MTDs and OBDs, with print and plot methods.}
#'     \item{\code{\link{oc_results}}}{Results of several designs in one long table, with print and plot methods.}
#'     \item{\code{\link{oc_compare}}}{Several designs judged against the true doses, with print and plot methods.}
#'     \item{\code{\link{oc_difference}}}{Differences between designs with their Monte Carlo errors, for designs simulated on the same patients (\code{paired = TRUE}, Sweeting et al., 2025) or on independent ones, with print and plot methods.}
#'   }
#'
#' @section Simulation over random scenarios:
#'   \describe{
#'     \item{\code{\link{random_tox_scenarios}}}{Many scenarios of DLT probabilities, generated at random, with print and plot methods.}
#'     \item{\code{\link{random_tox_resp_scenarios}}}{The same for DLT and response probabilities.}
#'     \item{\code{\link{sim_random_scenarios}}}{Operating characteristics of any design of the package over many scenarios in one call, with print and plot methods; several results go to \code{\link{oc_compare}} and \code{\link{oc_difference}}.}
#'   }
#'
#' @references
#'   Liu S. and Yuan, Y. (2015). Bayesian Optimal Interval Designs for Phase I Clinical
#'   Trials. Journal of the Royal Statistical Society: Series C, 64, 507-523.
#'
#'   Yan, F., Zhang, L., Zhou, Y., Pan, H., Liu, S. and Yuan, Y. (2020). BOIN: An R
#'   Package for Designing Single-Agent and Drug-Combination Dose-Finding Trials Using
#'   Bayesian Optimal Interval Designs. Journal of Statistical Software, 94(13), 1-32.
#'
#'   Yuan, Y., Lin, R., Li, D., Nie, L. and Warren, K. E. (2018). Time-to-Event
#'   Bayesian Optimal Interval Design to Accelerate Phase I Trials. Clinical
#'   Cancer Research, 24(20), 4921-4930.
#'
#'   Lin, R. and Yuan, Y. (2020). Time-to-Event Model-Assisted Designs for
#'   Dose-Finding Trials with Delayed Toxicity. Biostatistics, 21(4), 807-824.
#'
#'   Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
#'   Incorporating historical information to improve phase I clinical trials.
#'   Pharmaceutical Statistics, 20, 1017-1034. \doi{10.1002/pst.2121}
#'
#'   Mu, R., Yuan, Y., Xu, J., Mandrekar, S. J. and Yin, J. (2019). gBOIN: a
#'   unified model-assisted phase I trial design accounting for toxicity
#'   grades, and binary or continuous end points. Journal of the Royal
#'   Statistical Society: Series C, 68, 289-308. \doi{10.1111/rssc.12263}
#'
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#'   Sweeting, M., Slade, D., Jackson, D. and Brock, K. (2025). Potential
#'   outcome simulation for efficient head-to-head comparison of adaptive
#'   dose-finding designs. Biometrics, 81, ujaf012.
#'   \doi{10.1093/biomtc/ujaf012}
#'
#'   Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
#'   Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal Interval
#'   Design (BOIN). Clinical Cancer Research, 30(4), 673-679.
#'
#'   Chen, K., Zhao, Y., Takeda, K. and Yuan, Y. (2026). BE-BOIN: A Dose
#'   Optimization Design Accommodating Backfill and Late-Onset Toxicity.
#'   Therapeutic Innovation and Regulatory Science, 60(6), 1848-1860.
#'   \doi{10.1007/s43441-026-00994-0}
#'
#'   Lin, R. and Yin, G. (2017). Bayesian Optimal Interval Design for Dose
#'   Finding in Drug-Combination Trials. Statistical Methods in Medical
#'   Research, 26(5), 2155-2167.
#'
#'   Zhang, L. and Yuan, Y. (2016). A Practical Bayesian Design to Identify the
#'   Maximum Tolerated Dose Contour for Drug Combination Trials. Statistics in
#'   Medicine, 35(27), 4924-4936. \doi{10.1002/sim.7095}
#'
#'   Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian optimal
#'   interval design for dose finding based on both efficacy and toxicity
#'   outcomes. Pharmaceutical Statistics, 17(4), 383-395.
#'   \doi{10.1002/pst.1864}
#'
#'   Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET: Time-to-event
#'   Bayesian optimal interval design to accelerate dose-finding based on both
#'   efficacy and toxicity outcomes. Pharmaceutical Statistics, 19, 335-349.
#'   \doi{10.1002/pst.1995}
#'
#'   Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
#'   Bayesian optimal interval design using efficacy and toxicity outcomes for
#'   dose optimization. Pharmaceutical Statistics, 24, e2470.
#'   \doi{10.1002/pst.2470}
#'
#'   Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
#'   optimal interval design. Journal of Biopharmaceutical Statistics, 36(6),
#'   1699-1712. \doi{10.1080/10543406.2025.2602463}
#'
#'   Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
#'   Bayesian optimal interval design for optimal dose-finding accounting for
#'   ordinal graded efficacy and toxicity in early clinical trials. Biometrical
#'   Journal, 64(7), 1178-1191. \doi{10.1002/bimj.202100263}
#'
#'   Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
#'   TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval design
#'   to accelerate dose-finding accounting for ordinal graded efficacy and
#'   toxicity outcomes. Biometrical Journal, 65(7), 2200265.
#'   \doi{10.1002/bimj.202200265}
#'
#'   Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
#'   Bayesian optimal interval design considering efficacy and toxicity to
#'   identify the optimal dose combinations. Statistical Methods in Medical
#'   Research, 33(4), 716-727. \doi{10.1177/09622802241236936}
#'
#'   Chen, Y., Zhou, H., Nakajima, K. and He, P. (2026). BOIN Designs for Dose
#'   Escalation With Selected Dose Combinations in Oncology Phase I Trials.
#'   arXiv. \doi{10.48550/arXiv.2605.04212}
#'
#'   Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
#'   information to improve dose optimization design with toxicity and
#'   efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
#'   \doi{10.1002/pst.2281}
#'
#'   Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
#'   two-stage phase I/II trial design with backfill and joint monitoring for
#'   dose optimization. Pharmaceutical Statistics, 25, e70092.
#'   \doi{10.1002/pst.70092}
#'
#'   Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design for
#'   monotherapy and combination therapy. Statistical Methods in Medical
#'   Research, 35(12), 2597-2614. \doi{10.1177/09622802261488216}
#'
#'   Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A seamless two-stage
#'   dose optimization design integrating backfill and adaptive randomization.
#'   Clinical Trials, 22(4), 393-404. \doi{10.1177/17407745251350596}
#'
#'   Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
#'   optimal interval phase I/II trial design for utility-based dose finding
#'   in immunotherapy and targeted therapies. JCO Precision Oncology, 4,
#'   1393-1402. \doi{10.1200/PO.20.00257}
#'
#'   Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
#'   utility-based Bayesian optimal interval design for dose optimization in
#'   cancer drug-combination trials. Statistics in Biopharmaceutical Research,
#'   17(2), 266-276. \doi{10.1080/19466315.2024.2370403}
#'
#'   Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
#'   (2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
#'   optimal biological dose with late-onset toxicity and efficacy. Statistics
#'   in Medicine, 41(11), 1918-1931. \doi{10.1002/sim.9337}
#'
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(2), e2444.
#'   \doi{10.1002/pst.2444}
#'
#'   Zhou, Y., Lee, J. J. and Yuan, Y. (2019). A utility-based Bayesian optimal
#'   interval (U-BOIN) phase I/II design to identify the optimal biological
#'   dose for targeted and immune therapies. Statistics in Medicine, 38(28),
#'   S5299-S5316. \doi{10.1002/sim.8361}
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib simFastBOIN, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats pbeta uniroot
#' @importFrom utils globalVariables
## usethis namespace: end
NULL

# Column names of the data frames built inside plot_tox_cells(),
# plot.tite_boin_decision_table(), plot.decision_table_3p3(),
# plot.comb_boin_next() and plot.dose_next(), which ggplot2 resolves by
# non-standard evaluation.
globalVariables(c("n_pts", "n_tox", "decision", "n_pending", "fill_group",
                  "label", "dose_a", "dose_b", "status", "text_colour"))

# Column names of the data frames built inside the other plot methods of the
# decision tables and boundaries and their internal functions plot_et_cells(),
# plot_count_heatmap() and plot_region_bars().
globalVariables(c("n_resp", "cell_size", "shade", "region", "position",
                  "xmin", "xmax", "ymin", "ymax", "at", "vjust"))

# Column names of the data frames built inside plot.oc_scenarios(),
# plot.oc_results(), plot.oc_compare() and plot.oc_difference().
globalVariables(c("dose", "value", "series", "p_true", "design", "scenario",
                  "difference", "lower", "upper", "from_bottom"))

# Column name of the data frame built inside plot.random_scenarios(), beside
# those of the previous list, which plot.random_oc() uses as well.
globalVariables("curve")
