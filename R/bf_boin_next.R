#' Next Dose in a BF-BOIN Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the BOIN design
#'   with backfilling (BF-BOIN) of Zhao et al. (2024), or, while the last
#'   cohort is still under assessment, the dose for a patient who arrives now,
#'   from the entry and event times of the patients so far. The rules are those
#'   of \code{\link{sim_bf_boin}}, so the decisions taken during the trial are
#'   the ones whose operating characteristics it reports.
#'
#' @inheritParams sim_bf_boin
#' @inheritParams bf_boin_et_next
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}. The estimates are the DLT rates among the
#'   patients who have completed the assessment. \code{n_pending} counts the
#'   patients under assessment for DLTs.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. The dose of the next cohort is given
#'   once every patient of the last cohort has completed the DLT assessment.
#'   Until then a patient who arrives is backfilled, unless the data at a lower
#'   dose eliminate it; when the lowest dose is eliminated, the trial stops
#'   without waiting for the cohort. Doses once eliminated stay
#'   eliminated, so the function applies the elimination rule at the entry of
#'   every earlier patient, as the simulations do. A patient who arrived and
#'   was not enrolled is not in the data, so a dose that was eliminated at such
#'   an arrival only is not taken as eliminated later. The maximum numbers of
#'   cohorts and of patients are not checked.
#'
#'   Without a backfilled patient at a lower dose the decision is that of
#'   \code{\link{boin_decision_table}}. The BARD design of Zhao et al. (2025),
#'   \code{\link{sim_bard}}, runs its dose escalation with these rules, too;
#'   its second stage has \code{\link{bard_randomize}} and
#'   \code{\link{bard_select_obd}}.
#'
#' @references
#'   Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless Two-Stage
#'   Dose Optimization Design Integrating Backfill and Adaptive Randomization.
#'   Clinical Trials, 22(4), 393-404. \doi{10.1177/17407745251350596}
#'
#'   Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
#'   Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal Interval
#'   Design (BOIN). Clinical Cancer Research, 30(4), 673-679.
#'
#' @examples
#' # Two cohorts and one backfilled patient; windows of 30 days
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2, 1),
#'   cohort    = c(1, 1, 1, 2, 2, 2, NA),
#'   enter     = c(0, 10, 20, 50, 60, 70, 80),
#'   tox_time  = c(NA, NA, NA, NA, 75, NA, NA),
#'   resp_time = c(NA, 30, NA, 65, 80, NA, 95)
#' )
#'
#' # Day 90: a patient who arrives now is backfilled
#' bf_boin_next(target = 0.25, patients = patients, time = 90, n_doses = 5,
#'              window = 30)
#'
#' # Day 101: the dose of the third cohort
#' bf_boin_next(target = 0.25, patients = patients, time = 101, n_doses = 5,
#'              window = 30)
#'
#' @seealso \code{\link{sim_bf_boin}}, \code{\link{plot.dose_next}}
#' @export
bf_boin_next <- function(target, patients, time, n_doses, window,
                         resp_window = window, n_cap = 12,
                         backfill_dose = c("highest", "lowest"),
                         conflict_dose = c("highest", "lowest"),
                         n_earlystop = 18, p_saf = NULL, p_tox = NULL,
                         cutoff_eli = 0.95, extrasafe = FALSE, offset = 0.05,
                         stay_on_1_of_3 = FALSE,
                         n_earlystop_rule = c("with_stay", "simple")) {

  backfill_next_dose(
    design = "bf_boin", target = target, patients = patients, time = time,
    n_doses = n_doses, window = window, resp_window = resp_window,
    n_cap = n_cap, backfill_dose = match.arg(backfill_dose),
    conflict_dose = match.arg(conflict_dose), n_earlystop = n_earlystop,
    p_saf = p_saf, p_tox = p_tox, cutoff_eli = cutoff_eli,
    extrasafe = extrasafe, offset = offset,
    n_earlystop_rule = match.arg(n_earlystop_rule),
    stay_on_1_of_3 = stay_on_1_of_3
  )
}
