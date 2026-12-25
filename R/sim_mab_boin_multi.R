#' Operating Characteristics of the MAB-BOIN Design Across Scenarios
#'
#' @description
#'   Run \code{\link{sim_mab_boin}} for several scenarios of DLT and
#'   response probabilities with the same design and collect the results in
#'   one table.
#'
#' @inheritParams sim_mab_boin
#' @inheritParams sim_boin_et_multi
#'
#' @return
#'   An object of class \code{mab_boin_oc_multi}, which is a list with
#'   components
#'   \item{results}{Named list of \code{mab_boin_oc} objects, one per
#'     scenario.}
#'   \item{summary_table}{Data frame with seven rows per scenario, as shown
#'     by \code{\link{print.mab_boin_oc_multi}}.}
#'   \item{scenario_names}{Character vector of scenario names.}
#'   \item{n_doses}{Number of doses.}
#'   \item{call}{The matched call.}
#'
#' @details
#'   Every scenario is simulated with the same \code{seed}.
#'
#' @examples
#' scenarios <- list(
#'   "Example" = list(p_true = c(0.03, 0.05, 0.20, 0.22, 0.45),
#'                    p_resp = c(0.05, 0.10, 0.50, 0.68, 0.70)),
#'   "Plateau" = list(p_true = c(0.05, 0.10, 0.15, 0.30, 0.45),
#'                    p_resp = c(0.10, 0.30, 0.45, 0.50, 0.52))
#' )
#' res <- sim_mab_boin_multi(
#'   target = 0.30, target_resp = 0.25, scenarios = scenarios,
#'   n_cohort = 10, cohort_size = 3, window = 1, accrual_rate = 3,
#'   n_trials = 200, seed = 123
#' )
#' res
#'
#' @seealso \code{\link{sim_mab_boin}}
#' @export
sim_mab_boin_multi <- function(target, target_resp, scenarios, n_cohort,
                               cohort_size, window, accrual_rate,
                               resp_window = window,
                               algorithm = c("epsilon_greedy", "ucb",
                                             "thompson"),
                               safe_range = c("interim", "below"),
                               require_response = FALSE,
                               accrual = c("uniform", "exponential", "fixed"),
                               event_time = c("weibull", "uniform"),
                               late_fraction = 0.5, resp_late_fraction = 0.5,
                               resp_cor = 0.2, n_trials = 10000,
                               start_dose = 1, n_earlystop = 12,
                               n_elimination = 6, p_saf = NULL, p_tox = NULL,
                               cutoff_eli = 0.95, cutoff_eli_resp = 0.95,
                               psi00 = 40, psi11 = 60, psi_resp_no_dlt = 100,
                               psi_dlt_no_resp = 0, backfill_extension = 0,
                               keep_trials = FALSE, verbose = FALSE,
                               seed = 123, paired = FALSE) {

  call_expr <- match.call()
  algorithm <- match.arg(algorithm)
  safe_range <- match.arg(safe_range)
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  check_flag(verbose, "verbose")

  scenarios <- normalize_backfill_scenarios(scenarios)
  scenario_names <- vapply(scenarios, function(z) z$name, character(1))
  n_doses <- length(scenarios[[1L]]$p_true)

  results <- vector("list", length(scenarios))
  names(results) <- scenario_names

  for (i in seq_along(scenarios)) {
    if (verbose) {
      message("Scenario ", i, " of ", length(scenarios), ": ",
              scenario_names[i])
    }
    results[[i]] <- sim_mab_boin(
      target = target, target_resp = target_resp,
      p_true = scenarios[[i]]$p_true, p_resp = scenarios[[i]]$p_resp,
      n_cohort = n_cohort, cohort_size = cohort_size, window = window,
      accrual_rate = accrual_rate, resp_window = resp_window,
      algorithm = algorithm, safe_range = safe_range,
      require_response = require_response,
      accrual = accrual, event_time = event_time,
      late_fraction = late_fraction, resp_late_fraction = resp_late_fraction,
      resp_cor = resp_cor, n_trials = n_trials, start_dose = start_dose,
      n_earlystop = n_earlystop, n_elimination = n_elimination,
      p_saf = p_saf, p_tox = p_tox, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00, psi11 = psi11,
      psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp,
      backfill_extension = backfill_extension, keep_trials = keep_trials,
      verbose = FALSE, seed = seed, paired = paired
    )
  }

  structure(
    list(
      results = results,
      summary_table = bf_boin_et_multi_table(results, scenario_names),
      scenario_names = scenario_names,
      n_doses = n_doses,
      call = call_expr
    ),
    class = "mab_boin_oc_multi"
  )
}
