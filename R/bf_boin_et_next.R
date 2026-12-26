#' Next Dose in a BF-BOIN-ET Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the backfill
#'   BOIN-ET (BF-BOIN-ET) design of Takeda, Zhu and Hirakawa (2025), or, while
#'   the last cohort is still under assessment, the dose for a patient who
#'   arrives now, from the entry and event times of the patients so far. The
#'   rules are those of \code{\link{sim_bf_boin_et}}, so the decisions taken
#'   during the trial are the ones whose operating characteristics it reports.
#'
#' @inheritParams sim_bf_boin_et
#'
#' @param patients
#'   Data frame with one row per patient and the columns
#'   \describe{
#'     \item{\code{dose}}{Dose level of the patient, from 1.}
#'     \item{\code{cohort}}{Number of the dose-escalation cohort, 1, 2, ..., in
#'       the order of entry; \code{NA} for a backfilled patient.}
#'     \item{\code{enter}}{Time of entry.}
#'     \item{\code{tox_time}}{Time at which the patient had a DLT, on the same
#'       clock as \code{enter}; \code{NA} without a DLT.}
#'     \item{\code{resp_time}}{The same for the response.}
#'   }
#'   Events after \code{time} or outside the assessment window are not
#'   counted, and patients who enter after \code{time} are left out, so that a
#'   past decision can be looked up in the data of a later one.
#'
#' @param time
#'   Numeric scalar. The time of the decision, on the clock of
#'   \code{patients}.
#'
#' @param n_doses
#'   Integer scalar. Number of doses of the trial.
#'
#' @param window
#'   Numeric scalar. Length of the DLT assessment window, in the unit of the
#'   times.
#'
#' @param resp_window
#'   Numeric scalar. Length of the response assessment window. Defaults to
#'   \code{window}.
#'
#' @return
#'   An object of class \code{dose_next}, with a
#'   \code{\link[=print.dose_next]{print}} and a
#'   \code{\link[=plot.dose_next]{plot}} method, which is a list with components
#'   \item{design}{Name of the design.}
#'   \item{decision}{\code{"escalate"}, \code{"stay"}, \code{"de-escalate"},
#'     \code{"stop"} or \code{"wait"}, the last one while the design needs more
#'     data before it can treat the next cohort. For two drugs also
#'     \code{"move"}, for a combination that is neither higher nor lower, and
#'     \code{"new subtrial"}, and for the two-stage design
#'     \code{"second stage"}. When doses tie and the design chooses at random,
#'     the decisions they lead to are joined by \code{" or "}.}
#'   \item{next_dose}{Integer vector with the dose of the next cohort: more than
#'     one dose when doses tie and the design chooses at random, none when the
#'     trial stops or waits. For two drugs an integer matrix with the columns
#'     \code{dose_a} and \code{dose_b}.}
#'   \item{tie}{Whether doses tie.}
#'   \item{stop_reason}{Why the trial stops, otherwise \code{NA}.}
#'   \item{reason}{A sentence with the reason of the decision.}
#'   \item{note}{Further remarks: when the dose of the rule is excluded, which
#'     data exclude a dose, and the events and patients in the data that are not
#'     counted; a character vector that can be empty.}
#'   \item{backfill}{\code{NULL}, or for a design with backfilling a list
#'     with \code{dose}, the dose for a patient who arrives now (\code{NA}
#'     when none is open), \code{values}, the doses compared with their
#'     utilities or values, and \code{reason}.}
#'   \item{current}{Dose of the last cohort.}
#'   \item{doses}{Data frame with one row per dose: patients, patients with a
#'     pending assessment, events observed, the estimates behind the decision,
#'     whether the dose is excluded and, in \code{status}, one or more of
#'     \code{"current"}, \code{"excluded"}, \code{"backfill"} (the dose for a
#'     patient who arrives now) and \code{"next"} (the dose of the next cohort),
#'     or \code{"not treated"}. A dose without patients is excluded as well when
#'     a lower dose is excluded for its DLT data.}
#'   \item{rules, dims, settings}{The boundaries, the numbers of levels of two
#'     drugs and the arguments of the design.}
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. A cohort is finished once none of its
#'   DLT assessments is pending or, with \code{suspend}, once enough of the DLT
#'   assessments at the current dose are completed. The decision is that for
#'   the first patient of the next cohort; until then the design waits, and the
#'   patients who arrive are backfilled. When the last patient of the cohort
#'   has a DLT, the outcomes of the cohort can be known before the window of
#'   that patient ends. The simulations go on backfilling until it ends, unless
#'   every patient of the cohort has had a DLT. In that case the function gives
#'   both the decision and, in \code{backfill}, the dose for a patient who
#'   arrives before the end of the window.
#'
#'   Doses once excluded stay excluded, and the backfill doses are fixed at the
#'   decision for the current cohort. The function therefore takes the earlier
#'   decisions again, at the entry of the first patient of every cohort. As in
#'   the simulations, the first patient backfilled after a cohort is assigned
#'   from the rates of that decision and the others from the rates at their
#'   arrival. The function does not know the number of cohorts of the design:
#'   it does not end the trial at the last cohort, and it does not choose the
#'   backfill dose for the \code{backfill_extension} of the simulations.
#'
#'   As in \code{\link{sim_bf_boin_et}}, one DLT in 3 patients at the current
#'   dose always leads to a stay, even when 1 / 3 is above the de-escalation
#'   boundary that is shown. The probabilities of the exclusion rules count the
#'   patients still under assessment as patients without the event, so that a
#'   dose can be excluded early for its response data. When no higher dose is
#'   admissible the next cohort stays at the current dose, even if the response
#'   data exclude it; if the DLT data exclude it, the next cohort goes to the
#'   highest admissible dose below it. Doses are excluded at the decisions only:
#'   while the design waits, a remark tells when the data observed so far would
#'   exclude a dose for its DLTs.
#'
#'   The backfill doses follow from the last decision, not from the dose that
#'   was given after it. When the last cohort was treated at a lower dose than
#'   the design had called for, they can include that dose and higher ones.
#'
#' @references
#'   Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
#'   Bayesian optimal interval design using efficacy and toxicity outcomes for
#'   dose optimization. Pharmaceutical Statistics, 24, e2470.
#'   \doi{10.1002/pst.2470}
#'
#' @examples
#' # Two cohorts; days since the start of the trial, windows of 30 days
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 50, 60, 70),
#'   tox_time  = c(NA, NA, NA, NA, 75, NA),
#'   resp_time = c(NA, 30, NA, 65, 80, NA)
#' )
#'
#' # Day 80: the second cohort is still under assessment, and a patient who
#' # arrives now is backfilled
#' bf_boin_et_next(target = 0.30, target_resp = 0.25, patients = patients,
#'                 time = 80, n_doses = 5, window = 30)
#'
#' # Day 101: the dose of the third cohort
#' x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
#'                      patients = patients, time = 101, n_doses = 5,
#'                      window = 30)
#' x
#' x$next_dose
#'
#' @seealso \code{\link{sim_bf_boin_et}}, \code{\link{plot.dose_next}}
#' @export
bf_boin_et_next <- function(target, target_resp, patients, time, n_doses,
                            window, resp_window = window, n_earlystop = 12,
                            n_elimination = 6, suspend = 0, p_saf = NULL,
                            p_tox = NULL, p_saf_resp = NULL,
                            cutoff_eli = 0.95, cutoff_eli_resp = 0.90,
                            psi00 = 40, psi11 = 60, psi_resp_no_dlt = 100,
                            psi_dlt_no_resp = 0) {

  bf_boin_et_next_dose(
    target = target, target_resp = target_resp, patients = patients,
    time = time, n_doses = n_doses, window = window,
    resp_window = resp_window, n_earlystop = n_earlystop,
    n_elimination = n_elimination, suspend = suspend, p_saf = p_saf,
    p_tox = p_tox, p_saf_resp = p_saf_resp, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00, psi11 = psi11,
    psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp
  )
}
