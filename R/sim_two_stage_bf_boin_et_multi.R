#' Operating Characteristics of Two-Stage BF-BOIN-ET Across Scenarios
#'
#' @description
#'   Run \code{\link{sim_two_stage_bf_boin_et}} for several scenarios of DLT
#'   and response probabilities with the same design and collect the results
#'   in one table.
#'
#' @inheritParams sim_two_stage_bf_boin_et
#' @inheritParams sim_boin_et_multi
#'
#' @return
#'   An object of class \code{two_stage_bf_boin_et_oc_multi}, which is a list
#'   with components
#'   \item{results}{Named list of \code{two_stage_bf_boin_et_oc} objects, one
#'     per scenario.}
#'   \item{summary_table}{Data frame with ten rows per scenario, as shown by
#'     \code{\link{print.two_stage_bf_boin_et_oc_multi}}.}
#'   \item{scenario_names}{Character vector of scenario names.}
#'   \item{n_doses}{Number of doses.}
#'   \item{call}{The matched call.}
#'
#' @details
#'   Every scenario is simulated with the same \code{seed}.
#'
#' @examples
#' boundary <- two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#' # Scenarios 1 and 7 of Takeda et al. (2026)
#' scenarios <- list(
#'   "Scenario 1" = list(p_true = c(0.02, 0.05, 0.07, 0.10, 0.15),
#'                       p_resp = c(0.05, 0.08, 0.15, 0.30, 0.45)),
#'   "Scenario 7" = list(p_true = c(0.10, 0.15, 0.25, 0.35, 0.45),
#'                       p_resp = c(0.25, 0.45, 0.35, 0.30, 0.25))
#' )
#' res <- sim_two_stage_bf_boin_et_multi(
#'   target = 0.30, target_resp = 0.25, scenarios = scenarios,
#'   boundary = boundary, window = 1, accrual_rate = 3, n_trials = 200,
#'   seed = 123
#' )
#' res
#'
#' @seealso \code{\link{sim_two_stage_bf_boin_et}}
#' @export
sim_two_stage_bf_boin_et_multi <- function(target, target_resp, scenarios,
                                           boundary, window, accrual_rate,
                                           n_escalation = 36, cohort_size = 3,
                                           resp_window = window,
                                           accrual = c("uniform", "exponential",
                                                       "fixed"),
                                           event_time = c("weibull", "uniform"),
                                           late_fraction = 0.5,
                                           resp_late_fraction = 0.5,
                                           resp_cor = 0, n_trials = 10000,
                                           start_dose = 1, n_earlystop = 12,
                                           n_elimination = 6,
                                           backfill = c("utility", "equal"),
                                           backfill_extension = 0,
                                           n_candidates = 2, p_saf = NULL,
                                           p_tox = NULL, p_saf_resp = NULL,
                                           cutoff_eli = 0.95, psi00 = 40,
                                           psi11 = 60, psi_resp_no_dlt = 100,
                                           psi_dlt_no_resp = 0,
                                           bfboinet_compatible = FALSE,
                                           keep_trials = FALSE,
                                           verbose = FALSE, seed = 123,
                                           paired = FALSE) {

  call_expr <- match.call()
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  backfill <- match.arg(backfill)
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
    results[[i]] <- sim_two_stage_bf_boin_et(
      target = target, target_resp = target_resp,
      p_true = scenarios[[i]]$p_true, p_resp = scenarios[[i]]$p_resp,
      boundary = boundary, window = window, accrual_rate = accrual_rate,
      n_escalation = n_escalation, cohort_size = cohort_size,
      resp_window = resp_window, accrual = accrual, event_time = event_time,
      late_fraction = late_fraction, resp_late_fraction = resp_late_fraction,
      resp_cor = resp_cor, n_trials = n_trials, start_dose = start_dose,
      n_earlystop = n_earlystop, n_elimination = n_elimination,
      backfill = backfill, backfill_extension = backfill_extension,
      n_candidates = n_candidates, p_saf = p_saf, p_tox = p_tox,
      p_saf_resp = p_saf_resp, cutoff_eli = cutoff_eli, psi00 = psi00,
      psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
      psi_dlt_no_resp = psi_dlt_no_resp,
      bfboinet_compatible = bfboinet_compatible, keep_trials = keep_trials,
      verbose = FALSE, seed = seed, paired = paired
    )
  }

  structure(
    list(
      results = results,
      summary_table = bf_boin_et_multi_table(
        results, scenario_names, table_fun = two_stage_bf_boin_et_table
      ),
      scenario_names = scenario_names,
      n_doses = n_doses,
      call = call_expr
    ),
    class = "two_stage_bf_boin_et_oc_multi"
  )
}
