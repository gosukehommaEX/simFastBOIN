#' Next Dose Combination in a TITE-Comb-BOIN12 Trial
#'
#' @description
#'   Decide the dose combination of the next cohort of a trial run with the
#'   time-to-event version of the Comb-BOIN12 design (TITE-Comb-BOIN12) of Lu
#'   et al. (2025) from the entry and event times of the patients so far. The
#'   rules are those of \code{\link{sim_tite_comb_boin12}}, so the decisions
#'   taken during the trial are the ones whose operating characteristics it
#'   reports.
#'
#' @inheritParams tite_comb_boin12_simulate
#' @inheritParams tite_boin12_next
#'
#' @param patients
#'   Data frame with one row per patient and the columns of
#'   \code{\link{tite_boin_et_next}}, with \code{dose_a} and \code{dose_b}, the
#'   dose levels of drug A and of drug B, in the place of \code{dose}.
#'
#' @param n_doses
#'   Integer vector of length two. Numbers of dose levels of drug A and of
#'   drug B.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} has
#'   one row per combination, with the DLT and response rates in which a
#'   pending patient counts by the fraction of the window followed, and the
#'   desirability of every combination, the posterior probability that its mean
#'   utility exceeds the benchmark.
#'
#' @details
#'   The current combination is that of the last cohort, also when it is not the
#'   one that the design had called for. The decision needs a share
#'   \code{min_completed_share} of the patients at the current combination who
#'   have finished both assessments; until then the design waits. When
#'   combinations tie and the design chooses at random, the function returns
#'   all of them in \code{next_dose}. The maximum number of cohorts is not
#'   checked.
#'
#' @references
#'   Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
#'   utility-based Bayesian optimal interval design for dose optimization in
#'   cancer drug-combination trials. Statistics in Biopharmaceutical
#'   Research, 17(2), 266-276. \doi{10.1080/19466315.2024.2370403}
#'
#' @examples
#' patients <- data.frame(
#'   dose_a    = c(1, 1, 1, 1, 1, 1),
#'   dose_b    = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 70, 80, 90),
#'   tox_time  = c(NA, NA, NA, NA, 85, NA),
#'   resp_time = c(NA, 30, NA, 95, 100, NA)
#' )
#' x <- tite_comb_boin12_next(target = 0.35, target_resp = 0.25,
#'                            patients = patients, time = 131,
#'                            n_doses = c(3, 4), window = 30,
#'                            resp_window = 60)
#' x
#' x$next_dose
#'
#' @seealso \code{\link{sim_tite_comb_boin12}}, \code{\link{plot.dose_next}}
#' @export
tite_comb_boin12_next <- function(target, target_resp, patients, time,
                                  n_doses, window, resp_window = window,
                                  min_completed_share = 0.5,
                                  pending_estimate = c("conditional",
                                                       "marginal"),
                                  pending_use = c("all", "utility"),
                                  n_earlystop = NULL,
                                  n_earlystop_rule = c("with_stay", "simple"),
                                  p_saf = NULL, p_tox = NULL,
                                  cutoff_eli = 0.95, cutoff_eli_resp = 0.90,
                                  extrasafe = FALSE, offset = 0.05,
                                  psi00 = 40, psi11 = 60,
                                  benchmark_weight = 0.5,
                                  utility_prior = c(1, 1), n_star = 6,
                                  tie_break = c("higher", "random"),
                                  no_candidate = c("nearest", "stop")) {

  if (!is.numeric(n_doses) || length(n_doses) != 2L) {
    stop("'n_doses' must hold the numbers of dose levels of drug A and of ",
         "drug B", call. = FALSE)
  }
  check_count(n_doses[1L], "n_doses", 1L)
  check_count(n_doses[2L], "n_doses", 1L)
  n_doses <- as.integer(n_doses)
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses)
  boin12_next_dose(
    design = "TITE-Comb-BOIN12", target = target, target_resp = target_resp,
    patients = pts, time = time, dims = n_doses,
    current = pts$dose[length(pts$dose)] + 1L, window = window,
    resp_window = resp_window,
    rules = list(
      min_completed_share = min_completed_share,
      pending_estimate = match.arg(pending_estimate),
      pending_use = match.arg(pending_use), n_earlystop = n_earlystop,
      n_earlystop_rule = match.arg(n_earlystop_rule), p_saf = p_saf,
      p_tox = p_tox, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, extrasafe = extrasafe,
      offset = offset, psi00 = psi00, psi11 = psi11,
      benchmark_weight = benchmark_weight, utility_prior = utility_prior,
      n_star = n_star, tie_break = match.arg(tie_break),
      no_candidate = match.arg(no_candidate), explore_from = "any"
    ),
    settings = list(time = time, n_doses = n_doses, window = window,
                    resp_window = resp_window)
  )
}
