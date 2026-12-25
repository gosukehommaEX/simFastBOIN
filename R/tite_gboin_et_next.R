#' Next Dose in a TITE-gBOIN-ET Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the time-to-event
#'   generalized BOIN-ET (TITE-gBOIN-ET) design of Takeda, Yamaguchi, Taguri
#'   and Morita (2023), for toxicity and efficacy outcomes with several
#'   categories, from the entry and event times of the patients so far. The
#'   rules are those of \code{\link{sim_tite_gboin_et}}, so the decisions taken
#'   during the trial are the ones whose operating characteristics it reports.
#'
#' @inheritParams gboin_et_simulate
#' @inheritParams tite_boin_et_next
#'
#' @param patients
#'   Data frame with one row per patient and the columns of
#'   \code{\link{tite_boin_et_next}}, \code{tox_time} and \code{resp_time}
#'   being the times of the toxicity event and of the efficacy event, and
#'   \describe{
#'     \item{\code{tox_grade}}{Toxicity category of a patient with a toxicity
#'       event: 2, 3, ..., the position of its score in \code{score}. The first
#'       category is that of the patients without an event.}
#'     \item{\code{resp_grade}}{The same for the efficacy category and
#'       \code{score_resp}.}
#'   }
#'   The two columns are read for the patients with an event only.
#'
#' @param score
#'   Numeric vector. Score of each toxicity category, for example
#'   \code{c(0, 0.5, 1, 1.5)} for grades 0 or 1, 2, 3 and 4, the first one for
#'   the patients without a toxicity event. The scores are divided by their
#'   maximum.
#'
#' @param score_resp
#'   Numeric vector. Score of each efficacy category, for example
#'   \code{c(0, 1, 1.5)} for stable or progressive disease, partial response
#'   and complete response, the first one for the patients without an efficacy
#'   event. The scores are divided by their maximum.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} holds
#'   the totals of the scores as given, \code{tox_score} and
#'   \code{resp_score}, and the mean normalized scores, \code{tox_mean} and
#'   \code{resp_mean}, in which a pending patient counts by the fraction of
#'   the window followed. \code{ess_tox} and \code{ess_resp} are the numbers of
#'   patients counted in that way, the effective sample sizes of
#'   \code{\link{tite_boin_et_decision_table}}.
#'
#' @details
#'   The rules are those of \code{\link{tite_boin_et_next}} with the mean
#'   normalized scores in the place of the DLT and response rates.
#'   \code{\link{tite_boin_et_decision_table}} gives the limits of the decision
#'   in advance for every total score.
#'
#' @references
#'   Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
#'   TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
#'   design to accelerate dose-finding accounting for ordinal graded efficacy
#'   and toxicity outcomes. Biometrical Journal, 65(7), 2200265.
#'   \doi{10.1002/bimj.202200265}
#'
#' @examples
#' patients <- data.frame(
#'   dose       = c(1, 1, 1, 2, 2, 2),
#'   cohort     = c(1, 1, 1, 2, 2, 2),
#'   enter      = c(0, 10, 20, 60, 70, 80),
#'   tox_time   = c(NA, 15, NA, NA, 75, NA),
#'   tox_grade  = c(NA, 2, NA, NA, 3, NA),
#'   resp_time  = c(NA, 30, NA, 85, 90, NA),
#'   resp_grade = c(NA, 2, NA, 2, 3, NA)
#' )
#' tite_gboin_et_next(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
#'                    patients = patients, time = 100, n_doses = 5,
#'                    score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
#'                    window = 30, resp_window = 45)
#'
#' @seealso \code{\link{sim_tite_gboin_et}},
#'   \code{\link{tite_boin_et_decision_table}}, \code{\link{plot.dose_next}}
#' @export
tite_gboin_et_next <- function(target, target_resp, patients, time, n_doses,
                               score, score_resp, window,
                               resp_window = window,
                               min_completed_share = 0.5, n_earlystop = NULL,
                               p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                               lambda1 = NULL, lambda2 = NULL, eta1 = NULL,
                               cutoff_eli = 0.95, cutoff_eli_resp = 0.99,
                               p_eli = NULL, p_eli_resp = NULL,
                               boinet_compatible = FALSE,
                               prior = rep(1 / 6, 6)) {

  check_count(n_doses, "n_doses", 1L)
  check_next_scores(score, "score")
  check_next_scores(score_resp, "score_resp")
  bd <- gboin_et_boundary_arg(target, target_resp, p_saf, p_tox, p_saf_resp,
                              prior, lambda1, lambda2, eta1)
  eli <- boin_et_check_eli(p_eli, p_eli_resp, bd)
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses)
  category <- function(name, seen, n_cat) {
    if (!name %in% names(patients)) {
      stop("'patients' must have a column '", name, "'", call. = FALSE)
    }
    value <- as.numeric(patients[[name]])[pts$row][seen]
    if (any(!is.finite(value)) || any(value != round(value)) ||
        any(value < 2) || any(value > n_cat)) {
      stop("the column '", name, "' of 'patients' must hold a category from 2 ",
           "to ", n_cat, " for every patient with an event", call. = FALSE)
    }
    out <- integer(length(seen))
    out[seen] <- as.integer(value) - 1L
    out
  }
  pts$dlt <- category("tox_grade", pts$dlt == 1L, length(score))
  pts$resp <- category("resp_grade", pts$resp == 1L, length(score_resp))
  gboin_et_next_dose(
    design = "TITE-gBOIN-ET", patients = pts, time = time, n_doses = n_doses,
    current = pts$dose[length(pts$dose)] + 1L, score = score,
    score_resp = score_resp, window = window, resp_window = resp_window,
    min_completed_share = min_completed_share, n_earlystop = n_earlystop,
    boundary = bd, eli = eli, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, boinet_compatible = boinet_compatible,
    settings = list(time = time, n_doses = n_doses, score = score,
                    score_resp = score_resp, window = window,
                    resp_window = resp_window,
                    min_completed_share = min_completed_share, prior = prior)
  )
}
