#' Operating Characteristics of the PoP Design in Several Scenarios
#'
#' @description
#'   Run \code{\link{sim_pop}} for several true dose-toxicity curves with
#'   the same design, and collect the results in one table.
#'
#' @inheritParams sim_pop
#'
#' @param scenarios
#'   A list of scenarios, each a numeric vector of true DLT probabilities or
#'   a list with the components \code{name} and \code{p_true}, as for
#'   \code{\link{sim_boin_multi}}. Every scenario must have the same number
#'   of doses.
#'
#' @return
#'   An object of class \code{boin_oc_multi}, which is a list with components
#'   \item{results}{The result of \code{\link{sim_pop}} for every scenario.}
#'   \item{summary_table}{Data frame with the true DLT rates, the selection
#'     percentages and the average numbers of patients and DLTs of every
#'     scenario.}
#'   \item{scenario_names}{The names of the scenarios.}
#'   \item{n_doses}{The number of doses.}
#'   \item{call}{The call.}
#'
#' @details
#'   Every scenario is simulated with the same seed, as in
#'   \code{\link{sim_boin_multi}}.
#'
#' @references
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#' @examples
#' # Two of the scenarios of Table 3 of Fu, Zhou and Lee (2025)
#' res <- sim_pop_multi(
#'   target = 0.25,
#'   scenarios = list(
#'     "MTD at dose 2" = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
#'     "MTD at dose 3" = c(0.05, 0.10, 0.25, 0.32, 0.50, 0.60)
#'   ),
#'   n_cohort = 12,
#'   cohort_size = 3,
#'   n_trials = 300,
#'   seed = 123
#' )
#' res
#'
#' @seealso \code{\link{sim_pop}}, \code{\link{sim_boin_multi}}
#'
#' @export
sim_pop_multi <- function(target, scenarios, n_cohort, cohort_size,
                          n_trials = 10000, start_dose = 1,
                          cutoff_transition = 2.5, cutoff_exclusion = 5 / 24,
                          titration = FALSE, n_earlystop = NULL,
                          n_earlystop_rule = c("with_stay", "simple"),
                          cutoff_eli = 0.95, n_elimination = 3,
                          min_mtd_sample = 1, overdose_cutoff = NULL,
                          keep_trials = FALSE, verbose = FALSE, seed = 123,
                          paired = FALSE) {

  call_expr <- match.call()
  n_earlystop_rule <- match.arg(n_earlystop_rule)

  scenarios <- normalize_scenarios(scenarios)
  scenario_names <- vapply(scenarios, function(z) z$name, character(1))
  n_scenarios <- length(scenarios)
  n_doses <- length(scenarios[[1L]]$p_true)

  results <- vector("list", n_scenarios)
  names(results) <- scenario_names

  for (i in seq_len(n_scenarios)) {
    if (verbose) {
      message("Scenario ", i, " of ", n_scenarios, ": ", scenario_names[i])
    }
    results[[i]] <- sim_pop(
      target = target, p_true = scenarios[[i]]$p_true, n_cohort = n_cohort,
      cohort_size = cohort_size, n_trials = n_trials,
      start_dose = start_dose, cutoff_transition = cutoff_transition,
      cutoff_exclusion = cutoff_exclusion, titration = titration,
      n_earlystop = n_earlystop, n_earlystop_rule = n_earlystop_rule,
      cutoff_eli = cutoff_eli, n_elimination = n_elimination,
      min_mtd_sample = min_mtd_sample,
      overdose_cutoff = overdose_cutoff, keep_trials = keep_trials,
      verbose = FALSE, seed = seed, paired = paired
    )
  }

  summary_table <- oc_multi_table(results, scenario_names, n_doses)

  structure(
    list(
      results = results,
      summary_table = summary_table,
      scenario_names = scenario_names,
      n_doses = n_doses,
      call = call_expr
    ),
    class = "boin_oc_multi"
  )
}
