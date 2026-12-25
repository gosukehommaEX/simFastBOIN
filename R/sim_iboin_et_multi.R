#' Operating Characteristics of the iBOIN-ET Design in Several Scenarios
#'
#' @description
#'   Run \code{\link{sim_iboin_et}} for several scenarios of DLT and response
#'   probabilities with the same design and the same prior information, and
#'   collect the results in one table.
#'
#' @inheritParams sim_iboin_et
#' @inheritParams sim_boin_et_multi
#'
#' @return
#'   An object of class \code{boin_et_oc_multi}, which is a list with
#'   components
#'   \item{results}{The result of \code{\link{sim_iboin_et}} for every
#'     scenario.}
#'   \item{summary_table}{Data frame with six rows per scenario, as shown by
#'     \code{\link{print.boin_et_oc_multi}}.}
#'   \item{scenario_names}{The names of the scenarios.}
#'   \item{n_doses}{The number of doses.}
#'   \item{call}{The call.}
#'
#' @details
#'   Every scenario is simulated with the same seed, as in
#'   \code{\link{sim_boin_et_multi}}. The prior information belongs to the
#'   design and does not change with the scenario, so that the scenarios show
#'   how the design behaves when the prior information is right and when it is
#'   wrong.
#'
#' @references
#'   Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
#'   information to improve dose optimization design with toxicity and
#'   efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
#'   \doi{10.1002/pst.2281}
#'
#' @examples
#' # The prior OBD is dose 3; it is the true OBD in the first scenario only
#' scenarios <- list(
#'   list(name = "OBD at dose 3",
#'        p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
#'        p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70)),
#'   list(name = "OBD at dose 4",
#'        p_true = c(0.05, 0.10, 0.15, 0.30, 0.40),
#'        p_resp = c(0.05, 0.15, 0.25, 0.60, 0.40))
#' )
#' sim_iboin_et_multi(
#'   target = 0.30, target_resp = 0.50, scenarios = scenarios,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, n_cohort = 10, cohort_size = 3, n_trials = 300,
#'   cutoff_eli_resp = 0.99, seed = 123
#' )
#'
#' @seealso \code{\link{sim_iboin_et}}, \code{\link{sim_boin_et_multi}}
#'
#' @export
sim_iboin_et_multi <- function(target, target_resp, scenarios, skeleton,
                               skeleton_resp, prior_ess, n_cohort,
                               cohort_size, method = c("joint", "marginal"),
                               robust = FALSE, n_trials = 10000,
                               start_dose = 1, n_earlystop = NULL,
                               p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                               cutoff_eli = 0.90, cutoff_eli_resp = 0.90,
                               p_eli = NULL, p_eli_resp = NULL,
                               resp_cor = 0.2,
                               resp_cor_type = c("copula", "binary"),
                               est_method = c("observed", "fp_linear",
                                              "fp_logistic"),
                               obd_method = c("max_resp", "utility_weighted",
                                              "utility_truncated_linear",
                                              "utility_scoring"),
                               min_obd_sample = 6, w1 = 0.33, w2 = 1.09,
                               t_low = NULL, t_upp = NULL, e_low = NULL,
                               e_upp = NULL, psi00 = 40, psi11 = 60,
                               keep_trials = FALSE, verbose = FALSE,
                               seed = 123, paired = FALSE) {

  call_expr <- match.call()
  method <- match.arg(method)
  resp_cor_type <- match.arg(resp_cor_type)
  est_method <- match.arg(est_method)
  obd_method <- match.arg(obd_method)
  check_flag(verbose, "verbose")

  scenarios <- normalize_backfill_scenarios(scenarios)
  scenario_names <- vapply(scenarios, function(z) z$name, character(1))
  n_scenarios <- length(scenarios)
  n_doses <- length(scenarios[[1L]]$p_true)

  results <- vector("list", n_scenarios)
  names(results) <- scenario_names

  for (i in seq_len(n_scenarios)) {
    if (verbose) {
      message("Scenario ", i, " of ", n_scenarios, ": ", scenario_names[i])
    }
    results[[i]] <- sim_iboin_et(
      target = target, target_resp = target_resp,
      p_true = scenarios[[i]]$p_true, p_resp = scenarios[[i]]$p_resp,
      skeleton = skeleton, skeleton_resp = skeleton_resp,
      prior_ess = prior_ess, n_cohort = n_cohort, cohort_size = cohort_size,
      method = method, robust = robust, n_trials = n_trials,
      start_dose = start_dose, n_earlystop = n_earlystop, p_saf = p_saf,
      p_tox = p_tox, p_saf_resp = p_saf_resp, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, p_eli = p_eli,
      p_eli_resp = p_eli_resp, resp_cor = resp_cor,
      resp_cor_type = resp_cor_type, est_method = est_method,
      obd_method = obd_method, min_obd_sample = min_obd_sample, w1 = w1,
      w2 = w2, t_low = t_low, t_upp = t_upp, e_low = e_low, e_upp = e_upp,
      psi00 = psi00, psi11 = psi11, keep_trials = keep_trials,
      verbose = FALSE, seed = seed, paired = paired
    )
  }

  structure(
    list(
      results = results,
      summary_table = boin_et_multi_table(results, scenario_names, n_doses),
      scenario_names = scenario_names,
      n_doses = n_doses,
      call = call_expr
    ),
    class = "boin_et_oc_multi"
  )
}
