#' Operating Characteristics of the iBOIN-ET Design
#'
#' @description
#'   Simulate trials of the iBOIN-ET design of Zhao, Liu and Takeda (2023),
#'   the BOIN-ET design with prior information on the DLT and response
#'   probabilities of the doses, select the optimal biological dose (OBD) of
#'   each trial, and summarize how often each dose is selected and how many
#'   patients are treated at each dose.
#'
#' @inheritParams iboin_et_simulate
#' @inheritParams gboin_et_select_obd
#'
#' @param est_method
#'   Character scalar. Estimator of the response probabilities:
#'   \code{"observed"} (the default) for the observed rates,
#'   \code{"fp_logistic"} for the logistic regression with fractional
#'   polynomials of the article, which needs the 'mfp' package, or
#'   \code{"fp_linear"} for the linear fractional polynomial of
#'   \code{\link{gboin_et_select_obd}}.
#'
#' @param min_obd_sample
#'   Integer scalar. Only doses given to at least this many patients can be
#'   selected. Defaults to 6, the value of the article.
#'
#' @param keep_trials
#'   Logical scalar. Keep the simulated trials and the selected OBDs in the
#'   result. Defaults to \code{FALSE}.
#'
#' @param verbose
#'   Logical scalar. Report progress with messages. Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{boin_et_oc} with the components described in
#'   \code{\link{sim_boin_et}}. The component \code{design} is
#'   \code{"J-iBOIN-ET"} or \code{"M-iBOIN-ET"}, and instead of
#'   \code{lambda1}, \code{lambda2} and \code{eta1} the result holds
#'   \item{boundary}{The \code{\link{iboin_et_boundary}} object used, with
#'     the boundaries of every dose and number of patients.}
#'
#' @details
#'   The trials are simulated by \code{\link{iboin_et_simulate}}; see there
#'   for the exclusion rules, whose defaults follow the article and are
#'   stricter for the response data than those of \code{\link{sim_boin_et}}.
#'
#'   The OBD is selected by the rules of \code{\link{gboin_et_select_obd}}
#'   with the numbers of DLTs and responses in the place of the scores. The
#'   article estimates the DLT probabilities by isotonic regression, takes
#'   the dose with the estimate closest to \code{target} as the MTD, and
#'   selects the dose up to the MTD with the highest estimated response
#'   probability among those with at least six patients. The prior
#'   information does not enter the OBD selection. The article estimates the
#'   response probabilities by logistic regression with fractional
#'   polynomials (\code{est_method = "fp_logistic"}); the default, the
#'   observed rates, is faster.
#'
#' @references
#'   Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
#'   information to improve dose optimization design with toxicity and
#'   efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
#'   \doi{10.1002/pst.2281}
#'
#' @examples
#' # Scenario 1 of Zhao, Liu and Takeda (2023): the prior information points
#' # to the true OBD, dose 3
#' p_true <- c(0.05, 0.15, 0.30, 0.45, 0.55)
#' p_resp <- c(0.20, 0.35, 0.50, 0.60, 0.70)
#' oc <- sim_iboin_et(
#'   target = 0.30, target_resp = 0.50, p_true = p_true, p_resp = p_resp,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, n_cohort = 10, cohort_size = 3, n_trials = 1000,
#'   cutoff_eli_resp = 0.99, seed = 123
#' )
#' oc
#'
#' # The same trials without prior information
#' sim_iboin_et(
#'   target = 0.30, target_resp = 0.50, p_true = p_true, p_resp = p_resp,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 0, n_cohort = 10, cohort_size = 3, n_trials = 1000,
#'   cutoff_eli_resp = 0.99, seed = 123
#' )$sel_percent
#'
#' @seealso \code{\link{sim_iboin_et_multi}},
#'   \code{\link{iboin_et_simulate}}, \code{\link{iboin_et_boundary}},
#'   \code{\link{sim_boin_et}}, \code{\link{sim_iboin}}
#'
#' @export
sim_iboin_et <- function(target, target_resp, p_true, p_resp, skeleton,
                         skeleton_resp, prior_ess, n_cohort, cohort_size,
                         method = c("joint", "marginal"), robust = FALSE,
                         n_trials = 10000, start_dose = 1, n_earlystop = NULL,
                         p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                         cutoff_eli = 0.90, cutoff_eli_resp = 0.90,
                         p_eli = NULL, p_eli_resp = NULL, resp_cor = 0.2,
                         resp_cor_type = c("copula", "binary"),
                         est_method = c("observed", "fp_linear",
                                        "fp_logistic"),
                         obd_method = c("max_resp", "utility_weighted",
                                        "utility_truncated_linear",
                                        "utility_scoring"),
                         min_obd_sample = 6, w1 = 0.33, w2 = 1.09,
                         t_low = NULL, t_upp = NULL, e_low = NULL,
                         e_upp = NULL, psi00 = 40, psi11 = 60,
                         keep_trials = FALSE, verbose = FALSE, seed = 123,
                         paired = FALSE) {

  call_expr <- match.call()
  method <- match.arg(method)
  resp_cor_type <- match.arg(resp_cor_type)
  est_method <- match.arg(est_method)
  obd_method <- match.arg(obd_method)
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")

  if (verbose) message("Simulating ", n_trials, " trials ...")

  trials <- iboin_et_simulate(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, skeleton = skeleton, skeleton_resp = skeleton_resp,
    prior_ess = prior_ess, n_cohort = n_cohort, cohort_size = cohort_size,
    method = method, robust = robust, n_trials = n_trials,
    start_dose = start_dose, n_earlystop = n_earlystop, p_saf = p_saf,
    p_tox = p_tox, p_saf_resp = p_saf_resp, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, p_eli = p_eli,
    p_eli_resp = p_eli_resp, resp_cor = resp_cor,
    resp_cor_type = resp_cor_type, seed = seed, paired = paired
  )

  if (verbose) message("Selecting the OBD ...")

  set <- trials$settings
  selection <- gboin_et_select_obd(
    n_pts = trials$n_pts, n_tox = trials$n_tox, n_resp = trials$n_resp,
    target = target, target_resp = target_resp, p_saf = p_saf,
    p_tox = p_tox, p_saf_resp = p_saf_resp, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, p_eli = set$p_eli,
    p_eli_resp = set$p_eli_resp, est_method = est_method,
    obd_method = obd_method, min_obd_sample = min_obd_sample, w1 = w1,
    w2 = w2, t_low = t_low, t_upp = t_upp, e_low = e_low, e_upp = e_upp,
    psi00 = psi00, psi11 = psi11, early_stop = trials$early_stop
  )

  boin_et_summarize(
    trials, selection, est_method, obd_method,
    rule = list(min_obd_sample = min_obd_sample, w1 = w1, w2 = w2,
                t_low = t_low, t_upp = t_upp, e_low = e_low, e_upp = e_upp,
                psi00 = psi00, psi11 = psi11),
    keep_trials = keep_trials, call_expr = call_expr
  )
}
