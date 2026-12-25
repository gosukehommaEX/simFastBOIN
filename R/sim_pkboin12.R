#' Operating Characteristics of the PKBOIN-12 Design
#'
#' @description
#'   Simulate trials of the PKBOIN-12 design of Sun and Tu (2025) under one
#'   scenario of DLT and response probabilities and mean pharmacokinetic (PK)
#'   values, select the optimal biological dose (OBD) of each trial, and
#'   summarize how often each dose is selected and how many patients, DLTs and
#'   responses occur at each dose.
#'
#' @inheritParams pkboin12_simulate
#' @inheritParams pkboin12_select_obd
#' @inheritParams sim_boin12
#'
#' @return
#'   An object of class \code{boin12_oc}, as returned by
#'   \code{\link{sim_boin12}}, with \code{design} set to \code{"PKBOIN-12"}
#'   and the further components
#'   \item{pk_true, pk_target, pk_cut}{The mean PK values of the scenario, the
#'     target, and the cutoff of the mean PK value observed at a dose.}
#'   \item{pk_min_rule}{The rule of the lowest dose of the selection.}
#'   \code{percent_early_stop} counts the trials stopped because no dose was
#'   admissible or because the exposure of the highest dose was too low.
#'
#' @details
#'   The trials are simulated by \code{\link{pkboin12_simulate}} and the OBD
#'   is selected by \code{\link{pkboin12_select_obd}}; see there for the
#'   rules. The results of Sun and Tu (2025) follow
#'   \code{pk_min_rule = "closest_below"}.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(1), e2444.
#'   \doi{10.1002/pst.2444}
#'
#' @examples
#' # Scenario 5 of Sun and Tu (2025), 45 patients in cohorts of 3
#' oc <- sim_pkboin12(
#'   target = 0.35, target_resp = 0.25,
#'   p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
#'   p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
#'   pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
#'   n_cohort = 15, cohort_size = 3, n_trials = 1000, seed = 123
#' )
#' oc
#'
#' @seealso \code{\link{sim_pkboin12_multi}},
#'   \code{\link{pkboin12_simulate}}, \code{\link{pkboin12_select_obd}},
#'   \code{\link{sim_boin12}}
#'
#' @export
sim_pkboin12 <- function(target, target_resp, p_true, p_resp, pk_true,
                         pk_target, n_cohort, cohort_size, n_trials = 10000,
                         start_dose = 1, n_earlystop = NULL,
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
                         keep_trials = FALSE, verbose = FALSE, seed = 123,
                         paired = FALSE) {

  call_expr <- match.call()
  n_earlystop_rule <- match.arg(n_earlystop_rule)
  tie_break <- match.arg(tie_break)
  est_method <- match.arg(est_method)
  pk_min_rule <- match.arg(pk_min_rule)
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")

  if (verbose) message("Simulating ", n_trials, " trials ...")

  trials <- pkboin12_simulate(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, pk_true = pk_true, pk_target = pk_target,
    n_cohort = n_cohort, cohort_size = cohort_size, n_trials = n_trials,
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
