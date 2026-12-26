#' Next Dose in a BE-BOIN Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the BE-BOIN design
#'   of Chen et al. (2026), which allows for backfilling and for late-onset
#'   toxicity, or, while the design waits, the dose for a patient who arrives
#'   now, from the entry and event times of the patients so far. The rules are
#'   those of \code{\link{sim_be_boin}}, so the decisions taken during the
#'   trial are the ones whose operating characteristics it reports.
#'
#' @inheritParams sim_be_boin
#' @inheritParams bf_boin_et_next
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}. The estimates are the DLT rates with the
#'   pending patients imputed. \code{n_pending} counts the patients under
#'   assessment for DLTs.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. The dose of the next cohort is given
#'   as soon as the rules of TITE-BOIN allow a decision. Until then a patient
#'   who arrives is backfilled. Doses once eliminated stay eliminated, so the
#'   function applies the elimination rule at the entry of every earlier
#'   patient, as the simulations do. A patient who arrived and was not enrolled
#'   is not in the data, so a dose that was eliminated at such an arrival only
#'   is not taken as eliminated later. The maximum numbers of cohorts and of
#'   patients are not checked.
#'
#'   Without a backfilled patient at a lower dose the decision is that of
#'   \code{\link{tite_boin_decision_table}} with
#'   \code{method = "imputation"}.
#'
#'   Chen et al. (2026) allow a patient to be backfilled at a dose with at most
#'   \eqn{n_{cap}} patients. The function asks for fewer than \code{n_cap}
#'   patients, the rule of Zhao et al. (2024), so that a dose does not take more
#'   than \code{n_cap} patients by backfilling.
#'
#' @references
#'   Chen, K., Zhao, Y., Takeda, K. and Yuan, Y. (2026). BE-BOIN: A Dose
#'   Optimization Design Accommodating Backfill and Late-Onset Toxicity.
#'   Therapeutic Innovation and Regulatory Science, 60(6), 1848-1860.
#'   \doi{10.1007/s43441-026-00994-0}
#'
#' @examples
#' # Two cohorts and one backfilled patient; windows of 90 days
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2, 1),
#'   cohort    = c(1, 1, 1, 2, 2, 2, NA),
#'   enter     = c(0, 10, 20, 90, 100, 110, 125),
#'   tox_time  = c(NA, NA, NA, NA, 150, NA, NA),
#'   resp_time = c(NA, 50, NA, 140, NA, NA, 160)
#' )
#'
#' # Day 130: too many patients are pending
#' be_boin_next(target = 0.25, patients = patients, time = 130, n_doses = 5,
#'              window = 90)
#'
#' # Day 192: the dose of the third cohort, with one patient pending
#' be_boin_next(target = 0.25, patients = patients, time = 192, n_doses = 5,
#'              window = 90)
#'
#' @seealso \code{\link{sim_be_boin}}, \code{\link{plot.dose_next}}
#' @export
be_boin_next <- function(target, patients, time, n_doses, window,
                         resp_window = window, n_cap = 12,
                         backfill_dose = c("highest", "lowest"),
                         conflict_dose = c("lowest", "highest"),
                         max_pending_ratio = 0.49, min_completed = 0,
                         min_follow_up = 0.25, n_earlystop = 18,
                         p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                         extrasafe = FALSE, offset = 0.05,
                         n_earlystop_rule = c("with_stay", "simple")) {

  backfill_next_dose(
    design = "be_boin", target = target, patients = patients, time = time,
    n_doses = n_doses, window = window, resp_window = resp_window,
    n_cap = n_cap, backfill_dose = match.arg(backfill_dose),
    conflict_dose = match.arg(conflict_dose), n_earlystop = n_earlystop,
    p_saf = p_saf, p_tox = p_tox, cutoff_eli = cutoff_eli,
    extrasafe = extrasafe, offset = offset,
    n_earlystop_rule = match.arg(n_earlystop_rule),
    max_pending_ratio = max_pending_ratio, min_completed = min_completed,
    min_follow_up = min_follow_up
  )
}
