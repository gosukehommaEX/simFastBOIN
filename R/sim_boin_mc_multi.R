#' Operating Characteristics of the BOIN-MC Design Across Scenarios
#'
#' @description
#'   Run \code{\link{sim_boin_mc}} for several scenarios of DLT and response
#'   probabilities with the same design and collect the results in one table.
#'
#' @inheritParams sim_boin_mc
#'
#' @param scenarios
#'   List of scenarios. Each element is a list with the matrices \code{p_true}
#'   and \code{p_resp} (one row per level of drug A, one column per level of
#'   drug B, the first of which is drug A alone), and optionally \code{name}.
#'   Names of the list are used when \code{name} is absent. All scenarios must
#'   have the same numbers of levels.
#'
#' @return
#'   An object of class \code{boin_mc_oc_multi}, which is a list with
#'   components
#'   \item{results}{Named list of \code{boin_mc_oc} objects, one per scenario.}
#'   \item{summary_table}{Data frame with one row per scenario, as shown by
#'     \code{\link{print.boin_mc_oc_multi}}.}
#'   \item{scenario_names}{Character vector of scenario names.}
#'   \item{n_rows, n_cols}{Numbers of levels of drug A, and of drug B including
#'     drug A alone.}
#'   \item{call}{The matched call.}
#'
#' @details
#'   Every scenario is simulated with the same \code{seed}, so that a scenario
#'   simulated here matches the same scenario simulated on its own with
#'   \code{\link{sim_boin_mc}}.
#'
#' @references
#'   Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design for
#'   monotherapy and combination therapy. Statistical Methods in Medical
#'   Research, 35(12), 2597-2614. \doi{10.1177/09622802261488216}
#'
#' @examples
#' # Scenarios 1 and 4 of Takeda and Kojima (2026)
#' scenarios <- list(
#'   "Scenario 1" = list(
#'     p_true = cbind(c(0.01, 0.04, 0.11, 0.15, 0.30),
#'                    c(0.05, 0.10, 0.15, 0.30, 0.45),
#'                    c(0.07, 0.13, 0.30, 0.45, 0.55)),
#'     p_resp = cbind(c(0.10, 0.20, 0.30, 0.40, 0.60),
#'                    c(0.20, 0.30, 0.40, 0.60, 0.65),
#'                    c(0.30, 0.40, 0.60, 0.65, 0.70))),
#'   "Scenario 4" = list(
#'     p_true = cbind(c(0.15, 0.30, 0.45, 0.55, 0.65),
#'                    c(0.30, 0.45, 0.55, 0.65, 0.75),
#'                    c(0.45, 0.60, 0.70, 0.80, 0.85)),
#'     p_resp = cbind(c(0.30, 0.60, 0.60, 0.60, 0.60),
#'                    c(0.40, 0.60, 0.60, 0.60, 0.60),
#'                    c(0.50, 0.60, 0.60, 0.60, 0.60)))
#' )
#' res <- sim_boin_mc_multi(target = 0.30, target_resp = 0.25,
#'                          scenarios = scenarios, n_cohort = 10,
#'                          cohort_size = 3, window = 1, resp_window = 2,
#'                          accrual_rate = 2, n_trials = 100, seed = 1)
#' res
#'
#' @seealso \code{\link{sim_boin_mc}}, \code{\link{print.boin_mc_oc_multi}}
#'
#' @export
sim_boin_mc_multi <- function(target, target_resp, scenarios, n_cohort,
                              cohort_size, window, accrual_rate,
                              target_resp_comb = target_resp,
                              resp_window = window, backfill = TRUE,
                              comb_start = c("obd", "lowest"),
                              accrual = c("uniform", "exponential", "fixed"),
                              event_time = c("weibull", "uniform"),
                              late_fraction = 0.5, resp_late_fraction = 0.5,
                              resp_cor = 0.2, n_trials = 10000,
                              n_earlystop = 12, n_elimination = 6,
                              p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                              p_saf_resp_comb = NULL, cutoff_eli = 0.95,
                              cutoff_eli_resp = 0.95, psi00 = 40, psi11 = 60,
                              psi_resp_no_dlt = 100, psi_dlt_no_resp = 0,
                              backfill_extension = 4 * window,
                              boinmc_compatible = FALSE, keep_trials = FALSE,
                              verbose = FALSE, seed = 123, paired = FALSE) {

  call_expr <- match.call()
  comb_start <- match.arg(comb_start)
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  check_flag(verbose, "verbose")

  scenarios <- normalize_comb_resp_scenarios(scenarios)
  scenario_names <- vapply(scenarios, function(z) z$name, character(1))
  results <- vector("list", length(scenarios))
  names(results) <- scenario_names

  for (i in seq_along(scenarios)) {
    if (verbose) {
      message("Scenario ", i, " of ", length(scenarios), ": ",
              scenario_names[i])
    }
    results[[i]] <- sim_boin_mc(
      target = target, target_resp = target_resp,
      p_true = scenarios[[i]]$p_true, p_resp = scenarios[[i]]$p_resp,
      n_cohort = n_cohort, cohort_size = cohort_size, window = window,
      accrual_rate = accrual_rate, target_resp_comb = target_resp_comb,
      resp_window = resp_window, backfill = backfill, comb_start = comb_start,
      accrual = accrual, event_time = event_time,
      late_fraction = late_fraction, resp_late_fraction = resp_late_fraction,
      resp_cor = resp_cor, n_trials = n_trials, n_earlystop = n_earlystop,
      n_elimination = n_elimination, p_saf = p_saf, p_tox = p_tox,
      p_saf_resp = p_saf_resp, p_saf_resp_comb = p_saf_resp_comb,
      cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
      psi00 = psi00, psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
      psi_dlt_no_resp = psi_dlt_no_resp,
      backfill_extension = backfill_extension,
      boinmc_compatible = boinmc_compatible, keep_trials = keep_trials,
      verbose = FALSE, seed = seed, paired = paired
    )
  }

  structure(
    list(
      results = results,
      summary_table = comb_boin12_multi_table(results, scenario_names),
      scenario_names = scenario_names,
      n_rows = nrow(scenarios[[1L]]$p_true),
      n_cols = ncol(scenarios[[1L]]$p_true),
      call = call_expr
    ),
    class = "boin_mc_oc_multi"
  )
}
