#' Operating Characteristics of the BARD Design
#'
#' @description
#'   Simulate the seamless two-stage dose optimization design BARD (Backfill
#'   and Adaptive Randomization for Dose Optimization) of Zhao et al. (2025)
#'   many times under one scenario of DLT and response probabilities, and
#'   summarize how often each dose is selected as the optimal biological dose
#'   (OBD), how many patients are treated, how long the trials last and how
#'   well the prognostic factors are balanced between the two doses compared.
#'
#' @inheritParams sim_bf_boin
#' @inheritParams bard_select_obd
#'
#' @param target
#'   Numeric scalar. Target DLT probability of the first stage, for example
#'   0.25.
#'
#' @param n_cap
#'   Integer scalar. A dose is no longer backfilled once this many patients
#'   have been treated at it; the article counts the patients who can be
#'   evaluated. Not used when \code{backfill = FALSE}. Defaults to 12.
#'
#' @param n2
#'   Even integer scalar. Number of patients at the two doses at the end of the
#'   trial, \eqn{N_2} of the article, those of the first stage included when
#'   \code{combine_stages = TRUE}. Defaults to 40.
#'
#' @param covariate_effects
#'   Numeric vector. Log odds ratio of a response for each binary prognostic
#'   factor. Defaults to \code{c(1.7, -1.5, 0.4)}, the values of the article.
#'
#' @param covariate_prob
#'   Numeric scalar or a vector with one element per factor. Probability that a
#'   patient has the factor. Defaults to 0.5.
#'
#' @param covariate_balanced
#'   Logical vector with one element per factor. Whether the factor is known
#'   and enters the minimization. Defaults to \code{c(TRUE, TRUE, FALSE)}, two
#'   known factors and an unknown one, as in the article.
#'
#' @param randomization
#'   Character scalar. How the patients of the second stage are assigned to the
#'   two doses: \code{"minimization"} (the default), minimization given the
#'   patients of the first stage; or \code{"simple"}, a random order that gives
#'   both doses \code{n2 / 2} patients in the end.
#'
#' @param prob_min
#'   Numeric scalar. Probability \eqn{r} that a patient is assigned to the dose
#'   that leaves the smaller imbalance, from 0.5 to 1. Defaults to 0.95.
#'
#' @param backfill
#'   Logical scalar. Backfill lower doses in the first stage. With \code{FALSE}
#'   the first stage is a BOIN design. Defaults to \code{TRUE}.
#'
#' @param combine_stages
#'   Logical scalar. Count the patients of the first stage at the two doses in
#'   the minimization, in \code{n2} and in the selection of the OBD. With
#'   \code{FALSE}, \code{n2} new patients are enrolled and only their data are
#'   used. Defaults to \code{TRUE}.
#'
#' @param obd_rule
#'   Character scalar. The rule whose selection is returned as
#'   \code{sel_percent}, which \code{\link{oc_results}} and
#'   \code{\link{oc_compare}} use: \code{"margin"} (the default), the
#'   difference between the response rates, or \code{"utility"}. The results of
#'   both rules are always returned.
#'
#' @param tox_upper
#'   Numeric scalar. Highest acceptable DLT probability in the selection of the
#'   OBD. Defaults to \code{target + 0.05}.
#'
#' @param keep_trials
#'   Logical scalar. Keep the trial by trial data. Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{bard_oc}, which is a list with components
#'   \item{sel_percent}{Percentage of trials that select each dose as the OBD
#'     by \code{obd_rule}.}
#'   \item{sel_percent_margin, sel_percent_utility}{The same by each rule.}
#'   \item{percent_no_obd}{Percentage of trials without an OBD, the same for
#'     both rules.}
#'   \item{mtd_percent, percent_no_mtd}{The same for the MTD of the first
#'     stage.}
#'   \item{percent_two_doses, percent_one_dose}{Percentage of trials whose
#'     second stage compares two doses, and of those with the MTD at the lowest
#'     dose, whose second stage has this dose alone.}
#'   \item{n_pts_dose, n_stage1_dose, n_bf_dose, n_stage2_dose}{Average number
#'     of patients at each dose, in the first stage, backfilled in the first
#'     stage, and enrolled in the second stage. The totals begin with
#'     \code{total_}.}
#'   \item{n_tox_dose, n_resp_dose}{Average number of patients with a DLT and
#'     with a response at each dose, in both stages.}
#'   \item{duration, duration_stage1, duration_stage2}{Average duration of the
#'     trial and of its stages.}
#'   \item{imbalance}{Average imbalance of each factor: the absolute difference
#'     between the two doses in the percentage of patients who have the factor,
#'     among the patients used for the selection, over the trials with two
#'     doses.}
#'   \item{imbalance_allocation}{Average absolute difference between the
#'     numbers of patients at the two doses.}
#'   \item{difference}{Matrix with the bias and the mean squared error of the
#'     estimated difference, lower dose minus higher dose, in the response rate
#'     and in the DLT rate.}
#'   \item{intercept}{Intercept of the logistic model at each dose.}
#'   \item{stage1}{The first stage as the result of \code{\link{sim_bf_boin}}.}
#'   \item{trials}{When \code{keep_trials = TRUE}, the trial by trial data:
#'     matrices with one row per trial and one column per dose (\code{n_stage1},
#'     \code{n_bf}, \code{n_stage2}, \code{n_tox}, \code{n_resp}), the vectors
#'     \code{mtd}, \code{obd_margin}, \code{obd_utility},
#'     \code{duration_stage1} and \code{duration}, the array \code{outcome}
#'     (trial by dose, the lower one first, by outcome in the order of
#'     \code{utility}) with the data used for the selection, and the array
#'     \code{with_factor} (trial by dose by factor) with the numbers of these
#'     patients who have each factor.}
#'   and \code{design}, \code{target}, \code{p_true}, \code{p_resp},
#'   \code{n_doses}, \code{n_trials}, \code{lambda_e}, \code{lambda_d},
#'   \code{settings} and \code{call}.
#'
#' @details
#'   \strong{First stage.} A BF-BOIN trial as in \code{\link{sim_bf_boin}},
#'   whose arguments are passed on: with the same seed both give the same
#'   trials. It ends when every patient has completed the DLT assessment, and
#'   the MTD is selected from all patients.
#'
#'   \strong{Second stage.} The two doses are the MTD and the dose one level
#'   lower. New patients are enrolled one after the other, beginning with the
#'   first arrival after the end of the first stage, until \code{n2} patients
#'   have been treated at the two doses. The assignment is described in
#'   \code{\link{bard_randomize}}; when both doses leave the same imbalance,
#'   each has the probability 1/2. When the MTD is the lowest dose there is no
#'   lower dose, and the second stage treats patients at the MTD alone, up to
#'   \code{n2 / 2}. The article does not state this rule, but its sample sizes
#'   agree with it. A trial without an MTD has no second stage. The trial ends
#'   when the last patient has been followed for the longer of \code{window} and
#'   \code{resp_window}. When the first stage has already treated \code{n2}
#'   patients at the two doses, no new patients are enrolled and the trial ends
#'   with the DLT assessment of the first stage.
#'
#'   \strong{Selection.} \code{\link{bard_select_obd}} describes the two rules.
#'   The article does not state the priors of the DLT and the response
#'   probabilities behind the criteria of admissibility; \code{prior_tox} and
#'   \code{prior_resp} are uniform by default.
#'
#'   \strong{Prognostic factors.} The factors are independent, and a patient
#'   responds with the probability given by a logistic model with an intercept
#'   for every dose. The function solves the intercepts so that the average
#'   over the patients is \code{p_resp}. The factors have no effect on the DLT
#'   beyond the correlation \code{resp_cor} between the DLT and the response.
#'
#'   \strong{Comparators.} The components of the design can be switched off one
#'   by one. \code{backfill = FALSE}, \code{combine_stages = FALSE} and
#'   \code{randomization = "simple"} together give BOIN-SR, the comparator of
#'   the article. \code{combine_stages = FALSE} with the minimization gives its
#'   benchmark, a full Pocock-Simon randomization of \code{n2} patients. The
#'   version of the article whose first stage is a Bayesian logistic regression
#'   model is not available.
#'
#'   To reproduce Table 4 of the article, use \code{target = 0.25},
#'   \code{n_cohort = 10}, \code{cohort_size = 3}, \code{window = 1},
#'   \code{accrual_rate = 3}, \code{n_earlystop = 9},
#'   \code{stay_on_1_of_3 = TRUE}, \code{accrual = "uniform"} and
#'   \code{no_slot = "leave"}.
#'
#' @references
#'   Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless Two-Stage
#'   Dose Optimization Design Integrating Backfill and Adaptive Randomization.
#'   Clinical Trials, 22(4), 393-404. \doi{10.1177/17407745251350596}
#'
#'   Zhao, Y., Yuan, Y., Korn, E. L. and Freidlin, B. (2024). Backfilling
#'   Patients in Phase I Dose-Escalation Trials Using Bayesian Optimal Interval
#'   Design (BOIN). Clinical Cancer Research, 30(4), 673-679.
#'
#' @examples
#' # Scenario 2 of Zhao et al. (2025)
#' oc <- sim_bard(
#'   target = 0.25,
#'   p_true = c(0.04, 0.12, 0.25, 0.43, 0.63),
#'   p_resp = c(0.152, 0.181, 0.349, 0.439, 0.519),
#'   n_cohort = 10,
#'   cohort_size = 3,
#'   window = 1,
#'   accrual_rate = 3,
#'   n_earlystop = 9,
#'   stay_on_1_of_3 = TRUE,
#'   accrual = "uniform",
#'   no_slot = "leave",
#'   n_trials = 500,
#'   seed = 123
#' )
#' oc
#'
#' @seealso \code{\link{sim_bard_multi}}, \code{\link{bard_randomize}},
#'   \code{\link{bard_select_obd}}, \code{\link{sim_bf_boin}}
#'
#' @export
sim_bard <- function(target, p_true, p_resp, n_cohort, cohort_size, window,
                     accrual_rate, n2 = 40,
                     covariate_effects = c(1.7, -1.5, 0.4),
                     covariate_prob = 0.5,
                     covariate_balanced = c(TRUE, TRUE, FALSE),
                     randomization = c("minimization", "simple"),
                     prob_min = 0.95, backfill = TRUE, combine_stages = TRUE,
                     obd_rule = c("margin", "utility"), margin = 0.05,
                     utility = c(0, 30, 50, 100), tox_upper = target + 0.05,
                     resp_lower = 0.20, cutoff_tox = 0.90, cutoff_resp = 0.95,
                     prior_tox = c(1, 1), prior_resp = c(1, 1), n_cap = 12,
                     backfill_dose = c("highest", "lowest"),
                     conflict_dose = c("highest", "lowest"),
                     no_slot = c("wait", "leave"),
                     accrual = c("exponential", "uniform", "fixed"),
                     dlt_time = c("weibull", "uniform"), late_fraction = 0.5,
                     resp_window = window, resp_late_fraction = 0.5,
                     resp_cor = 0, n_trials = 10000, start_dose = 1,
                     n_earlystop = 18, p_saf = NULL, p_tox = NULL,
                     cutoff_eli = 0.95, extrasafe = FALSE, offset = 0.05,
                     stay_on_1_of_3 = FALSE, bound_mtd = FALSE,
                     mtd_max_estimate = NULL, min_mtd_sample = 1,
                     n_earlystop_rule = c("with_stay", "simple"),
                     keep_trials = FALSE, verbose = FALSE, seed = 123,
                     paired = FALSE) {

  call_expr <- match.call()
  randomization <- match.arg(randomization)
  obd_rule <- match.arg(obd_rule)
  accrual <- match.arg(accrual)
  check_flag(backfill, "backfill")
  check_flag(combine_stages, "combine_stages")
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")
  check_scalar_prob(target, "target")
  check_count(n2, "n2", 2L)
  if (n2 %% 2 != 0) {
    stop("'n2' must be an even whole number", call. = FALSE)
  }
  covariate_prob <- bard_check_covariates(
    covariate_effects, covariate_prob, covariate_balanced, randomization
  )
  if (!is.numeric(prob_min) || length(prob_min) != 1L ||
      !is.finite(prob_min) || prob_min < 0.5 || prob_min > 1) {
    stop("'prob_min' must be a single number from 0.5 to 1", call. = FALSE)
  }
  bard_check_rules(margin, utility, tox_upper, resp_lower, cutoff_tox,
                   cutoff_resp, prior_tox, prior_resp)

  if (verbose) message("Simulating the first stage ...")

  # A cap of one patient closes every dose that has been tried, so that no
  # patient is backfilled.
  if (backfill) check_count(n_cap, "n_cap", 1L)
  trials <- backfill_simulate(
    design = "bf_boin", target = target, p_true = p_true, p_resp = p_resp,
    n_cohort = n_cohort, cohort_size = cohort_size, window = window,
    accrual_rate = accrual_rate, n_cap = if (backfill) n_cap else 1L,
    backfill_dose = match.arg(backfill_dose),
    conflict_dose = match.arg(conflict_dose), no_slot = match.arg(no_slot),
    accrual = accrual, dlt_time = match.arg(dlt_time),
    late_fraction = late_fraction, resp_window = resp_window,
    resp_late_fraction = resp_late_fraction, resp_cor = resp_cor,
    max_pending_ratio = NULL, min_completed = NULL, min_follow_up = NULL,
    n_trials = n_trials, start_dose = start_dose, n_earlystop = n_earlystop,
    p_saf = p_saf, p_tox = p_tox, cutoff_eli = cutoff_eli,
    extrasafe = extrasafe, offset = offset, stay_on_1_of_3 = stay_on_1_of_3,
    n_earlystop_rule = match.arg(n_earlystop_rule), seed = seed,
    paired = paired, joint = TRUE
  )
  stage1 <- backfill_oc(trials, bound_mtd = bound_mtd,
                        mtd_max_estimate = mtd_max_estimate,
                        min_mtd_sample = min_mtd_sample,
                        overdose_cutoff = NULL, keep_trials = TRUE,
                        call_expr = call_expr)
  mtd <- as.integer(stage1$trials$mtd)
  stage1["trials"] <- list(NULL)

  if (verbose) message("Simulating the second stage ...")

  n_doses <- length(p_true)
  both <- trials$n_tox_resp
  outcome1 <- array(
    c(trials$n_tox - both, trials$n_pts - trials$n_tox - trials$n_resp + both,
      both, trials$n_resp - both), c(n_trials, n_doses, 4L)
  )
  storage.mode(outcome1) <- "integer"
  factors <- bard_factors(p_true, p_resp, resp_cor, covariate_effects,
                          covariate_prob)
  rows <- bard_factor_rows(factors, p_true, p_resp, resp_cor,
                           covariate_effects, covariate_prob)
  max_n <- max(trials$n_pts) + n2
  res <- bard_stage2_cpp(
    n_outcome = outcome1, mtd = mtd, duration = trials$duration,
    rules = bard_check_rules(margin, utility, tox_upper, resp_lower,
                             cutoff_tox, cutoff_resp, prior_tox, prior_resp,
                             max_n = max_n),
    stage2 = c(
      rows,
      list(n_doses = n_doses, n2 = as.integer(n2), combine = combine_stages,
           randomization = match(randomization,
                                 c("minimization", "simple")) - 1L,
           prob_min = as.numeric(prob_min),
           n_factors = length(covariate_effects),
           balanced = which(covariate_balanced) - 1L,
           accrual = match(accrual, c("exponential", "uniform", "fixed")) - 1L,
           accrual_rate = as.numeric(accrual_rate),
           follow_up = as.numeric(max(window, resp_window)))
    ),
    stream_seed = if (is.null(seed)) {
      floor(stats::runif(1L) * 2147483647)
    } else {
      as.numeric(seed)
    },
    paired_key = bard_paired_key(paired, seed)
  )

  settings <- c(
    trials$settings[!names(trials$settings) %in%
                      c("design", "seed", "paired")],
    list(n2 = n2, covariate_effects = covariate_effects,
         covariate_prob = covariate_prob,
         covariate_balanced = covariate_balanced,
         randomization = randomization, prob_min = prob_min,
         backfill = backfill, combine_stages = combine_stages,
         obd_rule = obd_rule, margin = margin, utility = utility,
         tox_upper = tox_upper, resp_lower = resp_lower,
         cutoff_tox = cutoff_tox, cutoff_resp = cutoff_resp,
         prior_tox = prior_tox, prior_resp = prior_resp, seed = seed,
         paired = paired)
  )
  settings$n_cap <- if (backfill) n_cap else NA_integer_

  bard_summarize(trials = trials, mtd = mtd, res = res, stage1 = stage1,
                 settings = settings, intercept = factors$intercept,
                 keep_trials = keep_trials, call_expr = call_expr)
}
