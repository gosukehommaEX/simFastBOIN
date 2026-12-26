#' Next Dose in a TITE-BOIN-ET Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the time-to-event
#'   BOIN-ET (TITE-BOIN-ET) design of Takeda, Morita and Taguri (2020) from the
#'   entry and event times of the patients so far. The rules are those of
#'   \code{\link{sim_tite_boin_et}}, so the decisions taken during the trial
#'   are the ones whose operating characteristics it reports.
#'
#' @inheritParams tite_boin_et_simulate
#' @inheritParams bf_boin_et_next
#'
#' @param patients
#'   Data frame with one row per patient and the columns
#'   \describe{
#'     \item{\code{dose}}{Dose level of the patient, from 1.}
#'     \item{\code{cohort}}{Number of the cohort, 1, 2, ..., in the order of
#'       entry.}
#'     \item{\code{enter}}{Time of entry.}
#'     \item{\code{tox_time}}{Time at which the patient had a DLT, on the same
#'       clock as \code{enter}; \code{NA} without a DLT.}
#'     \item{\code{resp_time}}{The same for the response.}
#'   }
#'   Events after \code{time} or outside the assessment window are not
#'   counted, and patients who enter after \code{time} are left out, so that a
#'   past decision can be looked up in the data of a later one.
#'
#' @param n_earlystop
#'   Integer scalar or \code{NULL}. The trial stops once a dose has this many
#'   patients. Defaults to \code{NULL}, no early stopping. Use the value of the
#'   simulations that support the protocol.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. The estimates are
#'   the DLT and response rates in which a pending patient counts by the
#'   fraction of the window followed.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. The decision needs a share
#'   \code{min_completed_share} of the patients at the current dose who have
#'   finished both assessments; until then the design waits.
#'
#'   When the DLT rate lies between \code{lambda1} and \code{lambda2} and the
#'   response rate is at most \code{eta1}, the design goes to the dose with the
#'   highest response rate among the current dose and its neighbors, an untried
#'   higher dose being preferred, and a tie is broken at random:
#'   \code{next_dose} then holds all tied doses. The maximum number of cohorts
#'   is not checked.
#'   \code{\link{tite_boin_et_decision_table}} gives the limits of the
#'   decision in advance for every number of events.
#'
#'   When the design calls for an escalation and no higher dose is admissible,
#'   the next cohort stays at the current dose, even when its response data
#'   exclude it; when its DLT data exclude it, the next cohort goes to the
#'   highest admissible dose below it.
#'
#' @references
#'   Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET: Time-to-event
#'   Bayesian optimal interval design to accelerate dose-finding based on both
#'   efficacy and toxicity outcomes. Pharmaceutical Statistics, 19,
#'   335-349. \doi{10.1002/pst.1995}
#'
#' @examples
#' # Two cohorts; windows of 30 days for DLTs and 45 days for responses
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 60, 70, 80),
#'   tox_time  = c(NA, NA, NA, NA, 75, NA),
#'   resp_time = c(NA, 30, NA, 85, 90, NA)
#' )
#' x <- tite_boin_et_next(target = 0.30, target_resp = 0.60,
#'                        patients = patients, time = 100, n_doses = 5,
#'                        window = 30, resp_window = 45)
#' x
#' x$next_dose
#'
#' @seealso \code{\link{sim_tite_boin_et}},
#'   \code{\link{tite_boin_et_decision_table}}, \code{\link{plot.dose_next}}
#' @export
tite_boin_et_next <- function(target, target_resp, patients, time, n_doses,
                              window, resp_window = window,
                              min_completed_share = 0.5, n_earlystop = NULL,
                              p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                              cutoff_eli = 0.95, cutoff_eli_resp = 0.99,
                              p_eli = NULL, p_eli_resp = NULL,
                              boinet_compatible = FALSE,
                              prior = rep(1 / 6, 6)) {

  check_count(n_doses, "n_doses", 1L)
  bd <- boin_et_boundary(target, target_resp, p_saf = p_saf, p_tox = p_tox,
                         p_saf_resp = p_saf_resp, prior = prior)
  eli <- boin_et_check_eli(p_eli, p_eli_resp, bd)
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses)
  gboin_et_next_dose(
    design = "TITE-BOIN-ET", patients = pts, time = time, n_doses = n_doses,
    current = pts$dose[length(pts$dose)] + 1L, score = c(0, 1),
    score_resp = c(0, 1), window = window, resp_window = resp_window,
    min_completed_share = min_completed_share, n_earlystop = n_earlystop,
    boundary = bd, eli = eli, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, boinet_compatible = boinet_compatible,
    settings = list(time = time, n_doses = n_doses, window = window,
                    resp_window = resp_window,
                    min_completed_share = min_completed_share, prior = prior)
  )
}
