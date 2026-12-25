#' Operating Characteristics of the BARD Design Across Several Scenarios
#'
#' @description
#'   Run \code{\link{sim_bard}} for several scenarios of DLT and response
#'   probabilities with the same design and collect the results in one table.
#'
#' @inheritParams sim_bard
#' @inheritParams sim_bf_boin_multi
#'
#' @return
#'   An object of class \code{bard_oc_multi}, which is a list with components
#'   \item{results}{Named list of \code{bard_oc} objects, one per scenario.}
#'   \item{summary_table}{Data frame with eleven rows per scenario, as shown by
#'     \code{\link{print.bard_oc_multi}}.}
#'   \item{scenario_names}{Character vector of scenario names.}
#'   \item{n_doses}{Number of doses.}
#'   \item{call}{The matched call.}
#'
#' @details
#'   Every scenario is simulated with the same \code{seed}, so that a scenario
#'   gives the same result here and in \code{\link{sim_bard}}.
#'
#' @examples
#' # Scenarios 2 and 6 of Zhao et al. (2025)
#' scenarios <- list(
#'   "Scenario 2" = list(p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
#'                       p_resp = c(0.152, 0.181, 0.349, 0.439, 0.519)),
#'   "Scenario 6" = list(p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
#'                       p_resp = c(0.181, 0.349, 0.349, 0.359, 0.359))
#' )
#' res <- sim_bard_multi(
#'   target = 0.25, scenarios = scenarios, n_cohort = 10, cohort_size = 3,
#'   window = 1, accrual_rate = 3, n_earlystop = 9, stay_on_1_of_3 = TRUE,
#'   accrual = "uniform", no_slot = "leave", n_trials = 200, seed = 123
#' )
#' res
#'
#' @seealso \code{\link{sim_bard}}
#' @export
sim_bard_multi <- function(target, scenarios, n_cohort, cohort_size, window,
                           accrual_rate, n2 = 40,
                           covariate_effects = c(1.7, -1.5, 0.4),
                           covariate_prob = 0.5,
                           covariate_balanced = c(TRUE, TRUE, FALSE),
                           randomization = c("minimization", "simple"),
                           prob_min = 0.95, backfill = TRUE,
                           combine_stages = TRUE,
                           obd_rule = c("margin", "utility"), margin = 0.05,
                           utility = c(0, 30, 50, 100),
                           tox_upper = target + 0.05, resp_lower = 0.20,
                           cutoff_tox = 0.90, cutoff_resp = 0.95,
                           prior_tox = c(1, 1), prior_resp = c(1, 1),
                           n_cap = 12, backfill_dose = c("highest", "lowest"),
                           conflict_dose = c("highest", "lowest"),
                           no_slot = c("wait", "leave"),
                           accrual = c("exponential", "uniform", "fixed"),
                           dlt_time = c("weibull", "uniform"),
                           late_fraction = 0.5, resp_window = window,
                           resp_late_fraction = 0.5, resp_cor = 0,
                           n_trials = 10000, start_dose = 1, n_earlystop = 18,
                           p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                           extrasafe = FALSE, offset = 0.05,
                           stay_on_1_of_3 = FALSE, bound_mtd = FALSE,
                           mtd_max_estimate = NULL, min_mtd_sample = 1,
                           n_earlystop_rule = c("with_stay", "simple"),
                           keep_trials = FALSE, verbose = FALSE, seed = 123,
                           paired = FALSE) {

  call_expr <- match.call()
  randomization <- match.arg(randomization)
  obd_rule <- match.arg(obd_rule)
  backfill_dose <- match.arg(backfill_dose)
  conflict_dose <- match.arg(conflict_dose)
  no_slot <- match.arg(no_slot)
  accrual <- match.arg(accrual)
  dlt_time <- match.arg(dlt_time)
  n_earlystop_rule <- match.arg(n_earlystop_rule)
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
    results[[i]] <- sim_bard(
      target = target, p_true = scenarios[[i]]$p_true,
      p_resp = scenarios[[i]]$p_resp, n_cohort = n_cohort,
      cohort_size = cohort_size, window = window, accrual_rate = accrual_rate,
      n2 = n2, covariate_effects = covariate_effects,
      covariate_prob = covariate_prob, covariate_balanced = covariate_balanced,
      randomization = randomization, prob_min = prob_min, backfill = backfill,
      combine_stages = combine_stages, obd_rule = obd_rule, margin = margin,
      utility = utility, tox_upper = tox_upper, resp_lower = resp_lower,
      cutoff_tox = cutoff_tox, cutoff_resp = cutoff_resp, prior_tox = prior_tox,
      prior_resp = prior_resp, n_cap = n_cap, backfill_dose = backfill_dose,
      conflict_dose = conflict_dose, no_slot = no_slot, accrual = accrual,
      dlt_time = dlt_time, late_fraction = late_fraction,
      resp_window = resp_window, resp_late_fraction = resp_late_fraction,
      resp_cor = resp_cor, n_trials = n_trials, start_dose = start_dose,
      n_earlystop = n_earlystop, p_saf = p_saf, p_tox = p_tox,
      cutoff_eli = cutoff_eli, extrasafe = extrasafe, offset = offset,
      stay_on_1_of_3 = stay_on_1_of_3, bound_mtd = bound_mtd,
      mtd_max_estimate = mtd_max_estimate, min_mtd_sample = min_mtd_sample,
      n_earlystop_rule = n_earlystop_rule, keep_trials = keep_trials,
      verbose = FALSE, seed = seed, paired = paired
    )
  }

  structure(
    list(
      results = results,
      summary_table = bf_boin_et_multi_table(results, scenario_names,
                                             table_fun = bard_table),
      scenario_names = scenario_names,
      n_doses = n_doses,
      call = call_expr
    ),
    class = "bard_oc_multi"
  )
}
