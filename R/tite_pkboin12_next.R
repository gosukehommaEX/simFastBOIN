#' Next Dose in a TITE-PKBOIN-12 Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the time-to-event
#'   PKBOIN-12 (TITE-PKBOIN-12) design of Sun and Tu (2025) from the entry and
#'   event times and the PK values of the patients so far. The rules are those
#'   of \code{\link{sim_tite_pkboin12}}, so the decisions taken during the
#'   trial are the ones whose operating characteristics it reports.
#'
#' @inheritParams sim_tite_pkboin12
#' @inheritParams tite_boin12_next
#'
#' @param patients
#'   Data frame with one row per patient and the columns of
#'   \code{\link{tite_boin_et_next}} and \code{pk}, the PK value of the patient,
#'   for example the AUC. As in the simulations, the PK values of all patients
#'   who have entered by \code{time} are taken as known.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} holds
#'   what \code{\link{tite_boin12_next}} gives and the mean PK value and the
#'   probability that the true mean is below \code{pk_target}, \code{pk_mean}
#'   and \code{prob_low}.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. The decision needs a share
#'   \code{min_completed_share} of the patients at the current dose who have
#'   finished both assessments; until then the design waits. Doses excluded for
#'   their low exposure stay excluded, so the function takes the earlier
#'   decisions again, at the entry of the first patient of every cohort. With
#'   \code{tie_break = "random"} the function returns all tied doses in
#'   \code{next_dose}. The maximum number of cohorts is not checked.
#'
#'   The exclusion for the DLTs follows the formula of the article for the
#'   estimated number of DLTs. While patients are under assessment it can
#'   exclude a dose, and stop the trial at the lowest one, earlier than Table 1
#'   of the article, which counts the observed DLTs; see
#'   \code{\link{tite_pkboin12_simulate}}. The dose is admissible again when the
#'   patients complete the assessment without a DLT.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(2), e2444.
#'   \doi{10.1002/pst.2444}
#'
#' @examples
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 70, 80, 90),
#'   tox_time  = c(NA, NA, NA, NA, 85, NA),
#'   resp_time = c(NA, 30, NA, 95, 100, NA),
#'   pk        = c(1500, 2100, 1800, 3900, 4600, 3500)
#' )
#' tite_pkboin12_next(target = 0.35, target_resp = 0.25, patients = patients,
#'                    time = 131, n_doses = 5, pk_target = 6000, window = 30,
#'                    resp_window = 60)
#'
#' @seealso \code{\link{sim_tite_pkboin12}}, \code{\link{plot.dose_next}}
#' @export
tite_pkboin12_next <- function(target, target_resp, patients, time, n_doses,
                               pk_target, window, resp_window = window,
                               min_completed_share = 0.5,
                               pending_estimate = c("conditional",
                                                    "marginal"),
                               n_earlystop = NULL,
                               n_earlystop_rule = c("with_stay", "simple"),
                               p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                               cutoff_eli_resp = 0.90, psi00 = 40, psi11 = 60,
                               benchmark_weight = 0.5,
                               utility_prior = c(1, 1), n_star = 6,
                               n_explore = 9,
                               tie_break = c("higher", "random"),
                               pk_low = NULL, cutoff_eli_pk = 0.95,
                               n_eli_pk = 6) {

  check_count(n_doses, "n_doses", 1L)
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses,
                            columns = "pk")
  boin12_next_dose(
    design = "TITE-PKBOIN-12", target = target, target_resp = target_resp,
    patients = pts, time = time, dims = n_doses,
    current = pts$dose[length(pts$dose)] + 1L, window = window,
    resp_window = resp_window,
    rules = list(
      min_completed_share = min_completed_share,
      pending_estimate = match.arg(pending_estimate),
      n_earlystop = n_earlystop, n_earlystop_rule = match.arg(n_earlystop_rule),
      p_saf = p_saf, p_tox = p_tox, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00, psi11 = psi11,
      benchmark_weight = benchmark_weight, utility_prior = utility_prior,
      n_star = n_star, n_explore = n_explore,
      tie_break = match.arg(tie_break), no_candidate = "nearest",
      explore_from = "any"
    ),
    pk = list(pk_target = pk_target, pk_low = pk_low,
              cutoff_eli_pk = cutoff_eli_pk, n_eli_pk = n_eli_pk),
    settings = list(time = time, n_doses = n_doses, window = window,
                    resp_window = resp_window)
  )
}
