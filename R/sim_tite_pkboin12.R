#' Operating Characteristics of the TITE-PKBOIN-12 Design
#'
#' @description
#'   Simulate trials of the TITE-PKBOIN-12 design of Sun and Tu (2025), in
#'   which the DLT and the response may be observed late, under one scenario
#'   of DLT and response probabilities and mean pharmacokinetic (PK) values,
#'   select the optimal biological dose (OBD) of each trial, and summarize how
#'   often each dose is selected, how many patients, DLTs and responses occur
#'   at each dose and how long the trials last.
#'
#' @inheritParams tite_pkboin12_simulate
#' @inheritParams sim_pkboin12
#'
#' @return
#'   An object of class \code{boin12_oc}, as returned by
#'   \code{\link{sim_pkboin12}}, with \code{design} set to
#'   \code{"TITE-PKBOIN-12"} and one more component
#'   \item{duration}{Average trial duration, in the unit of \code{window}.}
#'
#' @details
#'   The trials are simulated by \code{\link{tite_pkboin12_simulate}}, and the
#'   OBD of each trial is selected by \code{\link{pkboin12_select_obd}} from
#'   the complete data, after every patient has finished both assessments; see
#'   there for the rules.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(2), e2444.
#'   \doi{10.1002/pst.2444}
#'
#' @examples
#' # Scenario 5 of Sun and Tu (2025): windows of 30 and 60 days, three
#' # patients a month, 45 patients in cohorts of 3
#' oc <- sim_tite_pkboin12(
#'   target = 0.35, target_resp = 0.25,
#'   p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
#'   p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
#'   pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
#'   n_cohort = 15, cohort_size = 3, window = 30, resp_window = 60,
#'   accrual_rate = 3 / 30, event_time = "uniform", n_trials = 500,
#'   seed = 123
#' )
#' oc
#'
#' @seealso \code{\link{sim_tite_pkboin12_multi}},
#'   \code{\link{tite_pkboin12_simulate}},
#'   \code{\link{pkboin12_select_obd}}, \code{\link{sim_pkboin12}}
#'
#' @export
sim_tite_pkboin12 <- function(target, target_resp, p_true, p_resp, pk_true,
                              pk_target, n_cohort, cohort_size, window,
                              accrual_rate, resp_window = window,
                              accrual = c("uniform", "exponential", "fixed"),
                              event_time = c("weibull", "uniform"),
                              late_fraction = 0.5, resp_late_fraction = 0.5,
                              min_completed_share = 0.5,
                              pending_estimate = c("conditional", "marginal"),
                              n_trials = 10000, start_dose = 1,
                              n_earlystop = NULL,
                              n_earlystop_rule = c("with_stay", "simple"),
                              p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                              cutoff_eli_resp = 0.90, psi00 = 40, psi11 = 60,
                              benchmark_weight = 0.5, utility_prior = c(1, 1),
                              n_star = 6, n_explore = 9,
                              tie_break = c("higher", "random"), pk_low = NULL,
                              cutoff_eli_pk = 0.95, n_eli_pk = 6, pk_cv = 0.25,
                              pk_effect = 1, resp_cor = 0,
                              est_method = c("posterior_mean", "observed",
                                             "tail_probability"),
                              pk_min_rule = c("closest", "closest_below"),
                              keep_trials = FALSE, verbose = FALSE,
                              seed = 123, paired = FALSE) {

  call_expr <- match.call()
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  pending_estimate <- match.arg(pending_estimate)
  n_earlystop_rule <- match.arg(n_earlystop_rule)
  tie_break <- match.arg(tie_break)
  est_method <- match.arg(est_method)
  pk_min_rule <- match.arg(pk_min_rule)
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")

  if (verbose) message("Simulating ", n_trials, " trials ...")

  trials <- tite_pkboin12_simulate(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, pk_true = pk_true, pk_target = pk_target,
    n_cohort = n_cohort, cohort_size = cohort_size, window = window,
    accrual_rate = accrual_rate, resp_window = resp_window, accrual = accrual,
    event_time = event_time, late_fraction = late_fraction,
    resp_late_fraction = resp_late_fraction,
    min_completed_share = min_completed_share,
    pending_estimate = pending_estimate, n_trials = n_trials,
    start_dose = start_dose, n_earlystop = n_earlystop,
    n_earlystop_rule = n_earlystop_rule, p_saf = p_saf, p_tox = p_tox,
    cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00,
    psi11 = psi11, benchmark_weight = benchmark_weight,
    utility_prior = utility_prior, n_star = n_star, n_explore = n_explore,
    tie_break = tie_break, pk_low = pk_low, cutoff_eli_pk = cutoff_eli_pk,
    n_eli_pk = n_eli_pk, pk_cv = pk_cv, pk_effect = pk_effect,
    resp_cor = resp_cor, seed = seed, paired = paired
  )

  if (verbose) message("Selecting the OBD ...")

  selection <- pkboin12_select_obd(
    n_pts = trials$n_pts, n_tox = trials$n_tox, n_resp = trials$n_resp,
    n_tox_resp = trials$n_tox_resp, pk_mean = trials$pk_mean,
    pk_target = pk_target, target = target, target_resp = target_resp,
    pk_excluded = trials$pk_excluded, pk_min_rule = pk_min_rule,
    cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00,
    psi11 = psi11, benchmark_weight = benchmark_weight,
    utility_prior = utility_prior, est_method = est_method,
    early_stop = trials$early_stop
  )

  boin12_summarize(trials, selection, est_method, keep_trials, call_expr,
                   pk_min_rule = pk_min_rule)
}
