#' Next Dose in a TITE-BOIN12 Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the time-to-event
#'   BOIN12 (TITE-BOIN12) design of Zhou et al. (2022) from the entry and event
#'   times of the patients so far. The rules are those of
#'   \code{\link{sim_tite_boin12}}, so the decisions taken during the trial are
#'   the ones whose operating characteristics it reports.
#'
#' @inheritParams tite_boin12_simulate
#' @inheritParams tite_boin_et_next
#'
#' @param n_earlystop
#'   Integer scalar or \code{NULL}. The trial stops once the current dose has
#'   this many patients and, with \code{n_earlystop_rule = "with_stay"}, the
#'   decision is to stay there. Defaults to \code{NULL}, no early stopping. Use
#'   the value of the simulations that support the protocol.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} holds
#'   the DLT and response rates in which a pending patient counts by the
#'   fraction of the window followed, and the desirability of every dose, the
#'   posterior probability that its mean utility exceeds the benchmark.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. The decision needs a share
#'   \code{min_completed_share} of the patients at the current dose who have
#'   finished both assessments; until then the design waits. With
#'   \code{tie_break = "random"} the function returns all tied doses in
#'   \code{next_dose}. The maximum number of cohorts is not checked.
#'
#'   When neither the current dose nor a dose allowed for the next cohort is
#'   admissible, \code{no_candidate = "nearest"} gives the nearest admissible
#'   dose, which can be a higher one even though the DLT rate calls for a
#'   de-escalation; a remark then says so, and \code{no_candidate = "stop"}
#'   ends the trial instead.
#'
#'   With every assessment completed the desirabilities are those of
#'   \code{\link{boin12_decision_table}}.
#'
#' @references
#'   Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
#'   (2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
#'   optimal biological dose with late-onset toxicity and efficacy. Statistics
#'   in Medicine, 41(11), 1918-1931. \doi{10.1002/sim.9337}
#'
#' @examples
#' # Two cohorts; windows of 30 days for DLTs and 60 days for responses
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 70, 80, 90),
#'   tox_time  = c(NA, NA, NA, NA, 85, NA),
#'   resp_time = c(NA, 30, NA, 95, 100, NA)
#' )
#' x <- tite_boin12_next(target = 0.35, target_resp = 0.25,
#'                       patients = patients, time = 131, n_doses = 5,
#'                       window = 30, resp_window = 60)
#' x
#' x$next_dose
#'
#' @seealso \code{\link{sim_tite_boin12}}, \code{\link{boin12_decision_table}},
#'   \code{\link{plot.dose_next}}
#' @export
tite_boin12_next <- function(target, target_resp, patients, time, n_doses,
                             window, resp_window = window,
                             min_completed_share = 0.5,
                             pending_estimate = c("conditional", "marginal"),
                             n_earlystop = NULL,
                             n_earlystop_rule = c("with_stay", "simple"),
                             p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                             cutoff_eli_resp = 0.90, psi00 = 40, psi11 = 60,
                             benchmark_weight = 0.5, utility_prior = c(1, 1),
                             n_star = 6, n_explore = 9,
                             tie_break = c("higher", "random"),
                             no_candidate = c("nearest", "stop"),
                             explore_from = c("any", "admissible")) {

  check_count(n_doses, "n_doses", 1L)
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses)
  boin12_next_dose(
    design = "TITE-BOIN12", target = target, target_resp = target_resp,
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
      tie_break = match.arg(tie_break),
      no_candidate = match.arg(no_candidate),
      explore_from = match.arg(explore_from)
    ),
    settings = list(time = time, n_doses = n_doses, window = window,
                    resp_window = resp_window)
  )
}
