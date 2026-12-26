#' Next Dose in a gBOIN-ET Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the generalized
#'   BOIN-ET (gBOIN-ET) design of Takeda, Morita and Taguri (2022), for
#'   toxicity and efficacy outcomes with several categories, from the numbers
#'   of patients in every category at every dose. The rules are those of
#'   \code{\link{sim_gboin_et}}, so the decisions taken during the trial are
#'   the ones whose operating characteristics it reports.
#'
#' @inheritParams tite_gboin_et_next
#'
#' @param n_grade
#'   Integer matrix. Number of patients in each toxicity category (rows, in the
#'   order of \code{score}) at each dose (columns, in increasing order). Doses
#'   not tried have zeros.
#'
#' @param n_resp_grade
#'   Integer matrix with one column per dose. The same for the efficacy
#'   categories, in the order of \code{score_resp}. The totals of its columns
#'   must be those of \code{n_grade}.
#'
#' @param current
#'   Integer scalar. Dose level of the last cohort.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} holds
#'   the totals of the scores as given, \code{tox_score} and
#'   \code{resp_score}, and the mean normalized scores, \code{tox_mean} and
#'   \code{resp_mean}.
#'
#' @details
#'   When the mean toxicity score lies between \code{lambda1} and
#'   \code{lambda2} and the mean efficacy score is at most \code{eta1}, the
#'   design goes to the dose with the highest mean efficacy score among the
#'   current dose and its neighbors, an untried higher dose being preferred, and
#'   a tie is broken at random: \code{next_dose} then holds all tied doses. The
#'   maximum number of cohorts is not checked.
#'   \code{\link{gboin_et_decision_table}} gives the limits of the decision in
#'   advance for every number of patients.
#'
#'   When the design calls for an escalation and no higher dose is admissible,
#'   the next cohort stays at the current dose, even when its response data
#'   exclude it; when its DLT data exclude it, the next cohort goes to the
#'   highest admissible dose below it.
#'
#' @references
#'   Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
#'   Bayesian optimal interval design for optimal dose-finding accounting for
#'   ordinal graded efficacy and toxicity in early clinical trials.
#'   Biometrical Journal, 64(7), 1178-1191. \doi{10.1002/bimj.202100263}
#'
#' @examples
#' # Six patients at dose 1 and three at dose 2, of five doses
#' n_grade <- cbind(c(5, 1, 0, 0), c(1, 1, 1, 0), 0, 0, 0)
#' n_resp_grade <- cbind(c(5, 1, 0), c(1, 1, 1), 0, 0, 0)
#' gboin_et_next(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
#'               n_grade = n_grade, n_resp_grade = n_resp_grade, current = 2,
#'               score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5))
#'
#' @seealso \code{\link{sim_gboin_et}}, \code{\link{gboin_et_decision_table}},
#'   \code{\link{plot.dose_next}}
#' @export
gboin_et_next <- function(target, target_resp, n_grade, n_resp_grade, current,
                          score, score_resp, n_earlystop = NULL,
                          p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                          lambda1 = NULL, lambda2 = NULL, eta1 = NULL,
                          cutoff_eli = 0.95, cutoff_eli_resp = 0.99,
                          p_eli = NULL, p_eli_resp = NULL,
                          boinet_compatible = FALSE, prior = rep(1 / 6, 6)) {

  check_next_scores(score, "score")
  check_next_scores(score_resp, "score_resp")
  for (nm in c("n_grade", "n_resp_grade")) {
    value <- get(nm)
    n_cat <- length(if (nm == "n_grade") score else score_resp)
    if (!is.matrix(value) || !is.numeric(value) || nrow(value) != n_cat ||
        any(!is.finite(value)) || any(value < 0) ||
        any(value != round(value))) {
      stop("'", nm, "' must be a matrix of numbers of patients with one row ",
           "for each of the ", n_cat, " categories and one column for each ",
           "dose", call. = FALSE)
    }
  }
  n_doses <- ncol(n_grade)
  n_pts <- colSums(n_grade)
  if (ncol(n_resp_grade) != n_doses ||
      any(colSums(n_resp_grade) != n_pts)) {
    stop("'n_grade' and 'n_resp_grade' must have the same doses and the same ",
         "numbers of patients", call. = FALSE)
  }
  check_current_dose(current, n_pts)
  bd <- gboin_et_boundary_arg(target, target_resp, p_saf, p_tox, p_saf_resp,
                              prior, lambda1, lambda2, eta1)
  eli <- boin_et_check_eli(p_eli, p_eli_resp, bd)

  # One completed patient per count. The two outcomes enter the decision
  # through their totals, so that how they pair does not matter.
  total <- sum(n_pts)
  category <- function(counts) {
    unlist(lapply(seq_len(n_doses), function(j) {
      rep(seq_len(nrow(counts)) - 1L, counts[, j])
    }))
  }
  pts <- list(
    dose = rep(seq_len(n_doses) - 1L, n_pts), enter = numeric(total),
    end_tox = numeric(total), end_resp = numeric(total),
    dlt = category(n_grade), resp = category(n_resp_grade)
  )
  gboin_et_next_dose(
    design = "gBOIN-ET", patients = pts, time = 0, n_doses = n_doses,
    current = current, score = score, score_resp = score_resp, window = 1,
    resp_window = 1, min_completed_share = 0, n_earlystop = n_earlystop,
    boundary = bd, eli = eli, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, boinet_compatible = boinet_compatible,
    settings = list(score = score, score_resp = score_resp, prior = prior)
  )
}
