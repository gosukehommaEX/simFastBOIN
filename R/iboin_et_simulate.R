#' Simulate iBOIN-ET Trials
#'
#' @description
#'   Run the iBOIN-ET design of Zhao, Liu and Takeda (2023), the BOIN-ET
#'   design with prior information on the DLT and response probabilities, over
#'   many simulated trials and return the patient, DLT and response counts at
#'   every dose. This is the simulation engine behind
#'   \code{\link{sim_iboin_et}}.
#'
#' @inheritParams iboin_et_boundary
#' @inheritParams boin_et_simulate
#'
#' @param p_true
#'   Numeric vector of the same length as \code{skeleton}. True DLT
#'   probability at each dose level, in increasing dose order.
#'
#' @param cutoff_eli
#'   Numeric scalar. A dose is excluded for its DLT data when the posterior
#'   probability that its DLT probability exceeds \code{p_eli} is above this
#'   value. Defaults to 0.90, the value of the article.
#'
#' @param cutoff_eli_resp
#'   Numeric scalar. A dose is excluded for its response data when the
#'   posterior probability that its response probability is below
#'   \code{p_eli_resp} is above this value. Defaults to 0.90, the value of
#'   the article; see the details for its consequences.
#'
#' @param p_eli
#'   Numeric scalar or \code{NULL}. DLT probability used by the exclusion
#'   rule. Defaults to \code{target}.
#'
#' @param p_eli_resp
#'   Numeric scalar or \code{NULL}. Response probability used by the
#'   exclusion rule. Defaults to \code{target_resp}.
#'
#' @return
#'   An object of class \code{boin_et_trials} with the components described in
#'   \code{\link{boin_et_simulate}}. The component \code{design} is
#'   \code{"J-iBOIN-ET"} or \code{"M-iBOIN-ET"}, and \code{boundary} is the
#'   \code{\link{iboin_et_boundary}} object used.
#'
#' @details
#'   The trial runs as described in \code{\link{boin_et_simulate}}, with the
#'   boundaries of \code{\link{iboin_et_boundary}} for the current dose and
#'   the number of patients treated there. With the same seed and the same
#'   exclusion rules, a prior effective sample size of 0 at every dose gives
#'   the trials of \code{\link{boin_et_simulate}} one by one.
#'
#'   The defaults of the exclusion rules are those of Section 2.2.4 of Zhao et
#'   al. (2023), which differ from the defaults of
#'   \code{\link{boin_et_simulate}}: a dose is excluded when the posterior
#'   probability of a DLT probability below \code{target}, or that of a
#'   response probability above \code{target_resp}, is below 0.10, under
#'   uniform priors. With \code{target_resp = 0.50}, a dose without response
#'   among its first 3 patients is excluded for its response data, because
#'   the posterior probability is \eqn{0.5^4 = 0.0625}. In the ten
#'   scenarios of the article, about 30 to 70 percent of the trials of the
#'   joint design then end without an optimal dose. The operating
#'   characteristics in Table 3 of the article do not show this. They agree
#'   with simulations without exclusion rules, apart from Scenarios 2 and 3 and
#'   from the trials without an optimal dose of the joint design in Scenario 7.
#'   All of them agree with a rule that the article does not describe: a trial
#'   ends when the posterior probability of a DLT probability below 0.30 at the
#'   lowest dose is below about 0.2 while this is the current dose.
#'   \code{cutoff_eli_resp = 0.99}, the default of
#'   \code{\link{boin_et_simulate}}, makes the rule for the response data
#'   less strict. \code{inst/reproduce/reproduce_Zhao2023.R} compares the two
#'   settings with the article.
#'
#' @references
#'   Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
#'   information to improve dose optimization design with toxicity and
#'   efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
#'   \doi{10.1002/pst.2281}
#'
#' @examples
#' # Scenario 1 of Zhao, Liu and Takeda (2023)
#' trials <- iboin_et_simulate(
#'   target = 0.30, target_resp = 0.50,
#'   p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
#'   p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70),
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, n_cohort = 10, cohort_size = 3, n_trials = 200,
#'   cutoff_eli_resp = 0.99, seed = 123
#' )
#' trials
#'
#' @seealso \code{\link{sim_iboin_et}}, \code{\link{iboin_et_boundary}},
#'   \code{\link{boin_et_simulate}}
#'
#' @export
iboin_et_simulate <- function(target, target_resp, p_true, p_resp, skeleton,
                              skeleton_resp, prior_ess, n_cohort,
                              cohort_size, method = c("joint", "marginal"),
                              robust = FALSE, n_trials = 10000,
                              start_dose = 1, n_earlystop = NULL,
                              p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                              cutoff_eli = 0.90, cutoff_eli_resp = 0.90,
                              p_eli = NULL, p_eli_resp = NULL, resp_cor = 0.2,
                              resp_cor_type = c("copula", "binary"),
                              seed = 123, paired = FALSE) {

  method <- match.arg(method)
  resp_cor_type <- match.arg(resp_cor_type)

  check_p_true(p_true)
  n_doses <- length(p_true)
  if (!is.numeric(p_resp) || length(p_resp) != n_doses ||
      any(!is.finite(p_resp)) || any(p_resp < 0) || any(p_resp > 1)) {
    stop("'p_resp' must hold one response probability between 0 and 1 ",
         "per dose in 'p_true'", call. = FALSE)
  }
  if (length(skeleton) != n_doses) {
    stop("'skeleton' must have the same length as 'p_true'", call. = FALSE)
  }
  check_count(n_cohort, "n_cohort", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(start_dose, "start_dose", 1L)
  if (start_dose > n_doses) {
    stop("'start_dose' must not exceed the number of doses in 'p_true'",
         call. = FALSE)
  }
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  check_scalar_prob(resp_cor, "resp_cor", lower = -1, upper = 1)

  cohort_size_vec <- expand_cohort_size(cohort_size, n_cohort)
  max_total_pts <- sum(cohort_size_vec)
  if (is.null(n_earlystop)) n_earlystop <- max_total_pts
  check_count(n_earlystop, "n_earlystop", 1L)

  bd <- iboin_et_boundary(target, target_resp, skeleton, skeleton_resp,
                          prior_ess, max_n = max_total_pts, method = method,
                          robust = robust, p_saf = p_saf, p_tox = p_tox,
                          p_saf_resp = p_saf_resp)
  if (is.null(p_eli_resp)) p_eli_resp <- bd$target_resp
  eli <- boin_et_check_eli(p_eli, p_eli_resp, bd)
  adm <- boin_et_admissible_table(eli$p_eli, eli$p_eli_resp, cutoff_eli,
                                  cutoff_eli_resp, max_total_pts)

  if (resp_cor_type == "binary") {
    link <- boin_et_resp_link(p_true, p_resp, resp_cor)
  } else {
    link <- list(q0 = rep(0, n_doses), q1 = rep(0, n_doses))
  }

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  res <- boin_et_simulate_cpp(
    n_trials = as.integer(n_trials),
    p_true = as.numeric(p_true),
    p_resp = as.numeric(p_resp),
    q0 = as.numeric(link$q0),
    q1 = as.numeric(link$q1),
    cor_type = if (resp_cor_type == "binary") 1L else 0L,
    resp_cor = as.numeric(resp_cor),
    cohort_size = cohort_size_vec,
    start_dose = as.integer(start_dose),
    n_earlystop = as.integer(n_earlystop),
    dec = as.integer(iboin_et_decision_codes(bd)),
    tox_ok = as.integer(adm$tox_ok),
    resp_ok = as.integer(adm$resp_ok),
    max_n = as.integer(max_total_pts),
    boinet_compatible = 0L,
    dec_by_dose = TRUE,
    paired_key = paired_key(paired)
  )

  dose_names <- paste0("DL", seq_len(n_doses))
  colnames(res$n_pts) <- dose_names
  colnames(res$n_tox) <- dose_names
  colnames(res$n_resp) <- dose_names

  structure(
    list(
      n_pts = res$n_pts,
      n_tox = res$n_tox,
      n_resp = res$n_resp,
      cohorts_used = res$cohorts_used,
      stop_reason = boin_et_stop_reasons()[res$stop_code + 1L],
      early_stop = res$stop_code <= 1L,
      design = iboin_et_design_name(method),
      boundary = bd,
      settings = list(
        target = bd$target,
        target_resp = bd$target_resp,
        p_true = p_true,
        p_resp = p_resp,
        skeleton = skeleton,
        skeleton_resp = skeleton_resp,
        prior_ess = bd$prior_ess,
        method = method,
        robust = robust,
        n_cohort = n_cohort,
        cohort_size = cohort_size_vec,
        n_trials = n_trials,
        start_dose = start_dose,
        n_earlystop = n_earlystop,
        p_saf = bd$p_saf,
        p_tox = bd$p_tox,
        p_saf_resp = bd$p_saf_resp,
        cutoff_eli = cutoff_eli,
        cutoff_eli_resp = cutoff_eli_resp,
        p_eli = eli$p_eli,
        p_eli_resp = eli$p_eli_resp,
        resp_cor = resp_cor,
        resp_cor_type = resp_cor_type,
        max_total_pts = max_total_pts,
        seed = seed,
        paired = paired
      )
    ),
    class = "boin_et_trials"
  )
}
