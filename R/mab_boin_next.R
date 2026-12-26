#' Next Dose in a MAB-BOIN Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the multi-armed
#'   bandits backfill BOIN (MAB-BOIN) design of Kojima and Takeda (2026), or,
#'   while the last cohort is still under assessment, the dose for a patient
#'   who arrives now, from the entry and event times of the patients so far.
#'   The rules are those of \code{\link{sim_mab_boin}}, so the decisions taken
#'   during the trial are the ones whose operating characteristics it reports.
#'
#' @inheritParams sim_mab_boin
#' @inheritParams bf_boin_et_next
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}. While the design waits, \code{backfill}
#'   holds the values of the algorithm for the candidate doses, which the
#'   column \code{value} of \code{doses} repeats.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. The dose of the next cohort is given
#'   once none of the DLT assessments of the last cohort is pending. As in the
#'   simulations and in the example of Kojima and Takeda (2026), backfilling
#'   goes on until the DLT window of the last patient of the cohort ends,
#'   unless every patient of the cohort has had a DLT; a backfill dose is given
#'   as well when a DLT has ended the assessments before. Doses once excluded
#'   stay excluded, so the function takes the earlier decisions again, at the
#'   entry of the first patient of every cohort.
#'
#'   The probabilities of the exclusion rules count the patients still under
#'   assessment as patients without the event. When the responses are assessed
#'   for a long time, a dose can therefore be excluded for its response data
#'   before the responses are seen, and it is not reopened when they follow; a
#'   remark tells how many of its patients are still under assessment. When no
#'   higher dose is admissible and the response data exclude the current dose,
#'   the trial stops, as described in \code{\link{sim_mab_boin}}.
#'
#'   With \code{algorithm = "thompson"} the values are random draws from the
#'   random number generator of R: call \code{\link{set.seed}} first to
#'   document an assignment. A single candidate is chosen without a draw, and
#'   its value is the posterior mean.
#'
#'   Kojima and Takeda (2026) follow the patients of one trial in their
#'   supporting information. The function gives the same doses and estimates,
#'   except for one dose for which the supporting information prints 0.200
#'   where its data give 2 / 7. The example goes on backfilling a dose with 12
#'   patients, so that it needs a higher \code{n_earlystop} than the default,
#'   the value of the simulations of the article.
#'
#' @references
#'   Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
#'   optimal interval design. Journal of Biopharmaceutical Statistics, 36(6),
#'   1699-1712. \doi{10.1080/10543406.2025.2602463}
#'
#' @examples
#' # The first two cohorts of the trial in the supporting information of
#' # Kojima and Takeda (2026), with two patients backfilled at dose 1
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, NA, NA, 2, 2, 2),
#'   enter     = c(1, 11, 31, 41, 51, 61, 81, 91),
#'   tox_time  = NA,
#'   resp_time = c(NA, NA, NA, 41, NA, NA, 81, NA)
#' )
#'
#' # The patient who arrives on day 101 is backfilled at dose 2
#' x <- mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
#'                    time = 101, n_doses = 6, window = 30, resp_window = 45)
#' x
#' x$backfill$dose
#'
#' # The upper confidence bound chooses the same dose
#' mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
#'               time = 101, n_doses = 6, window = 30, resp_window = 45,
#'               algorithm = "ucb")$backfill
#'
#' @seealso \code{\link{sim_mab_boin}}, \code{\link{plot.dose_next}}
#' @export
mab_boin_next <- function(target, target_resp, patients, time, n_doses,
                          window, resp_window = window,
                          algorithm = c("epsilon_greedy", "ucb", "thompson"),
                          safe_range = c("interim", "below"),
                          require_response = FALSE, n_earlystop = 12,
                          n_elimination = 6, p_saf = NULL, p_tox = NULL,
                          cutoff_eli = 0.95, cutoff_eli_resp = 0.95) {

  algorithm <- match.arg(algorithm)
  safe_range <- match.arg(safe_range)
  check_flag(require_response, "require_response")
  bf_boin_et_next_dose(
    target = target, target_resp = target_resp, patients = patients,
    time = time, n_doses = n_doses, window = window,
    resp_window = resp_window, n_earlystop = n_earlystop,
    n_elimination = n_elimination, suspend = 0, p_saf = p_saf, p_tox = p_tox,
    p_saf_resp = NULL, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, psi00 = 40, psi11 = 60,
    psi_resp_no_dlt = 100, psi_dlt_no_resp = 0, algorithm = algorithm,
    safe_range = safe_range, require_response = require_response
  )
}
