#' Simulate TITE-PKBOIN-12 Trials
#'
#' @description
#'   Simulate trials of the TITE-PKBOIN-12 design of Sun and Tu (2025), the
#'   time-to-event version of PKBOIN-12, in which patients arrive over time
#'   and the decisions use the DLTs and responses still pending as in
#'   TITE-BOIN12 (Zhou et al., 2022). The pharmacokinetic (PK) value of a
#'   patient is known at the next decision. This is the simulation engine
#'   behind \code{\link{sim_tite_pkboin12}}.
#'
#' @inheritParams pkboin12_simulate
#' @inheritParams tite_boin12_simulate
#'
#' @param resp_cor
#'   Numeric scalar between -1 and 1. Correlation of the Gaussian copula that
#'   links the DLT and the response of a patient, given the PK value, and
#'   their times. Defaults to 0.
#'
#' @return
#'   An object of class \code{boin12_trials}, as returned by
#'   \code{\link{pkboin12_simulate}}, with \code{design} set to
#'   \code{"TITE-PKBOIN-12"} and one more component
#'   \item{duration}{Numeric vector of the duration of each trial: the time at
#'     which every patient has finished both assessments, or the time of the
#'     decision that stopped the trial early.}
#'   The DLTs and responses are the final outcomes of all the patients.
#'
#' @details
#'   The arrivals, the waiting time of a decision and the estimates from the
#'   pending outcomes are those of \code{\link{tite_boin12_simulate}}, and the
#'   decisions follow the rules of \code{\link{pkboin12_simulate}} with the
#'   estimate \code{pi_hat} of the DLT probability in the place of the DLT
#'   rate. The one difference from TITE-BOIN12 is in the exclusion rules for
#'   the DLTs and the responses. As Sun and Tu (2025) write, they use the
#'   posterior given \code{pi_hat} and all the \code{n} patients treated at
#'   the dose, Beta(1 + \code{n * pi_hat}, 1 + \code{n * (1 - pi_hat)}),
#'   instead of the approximated likelihood.
#'
#'   Table 1 of the article and the program of the authors exclude a dose for
#'   its DLTs at whole numbers of DLTs instead, for example 3 DLTs in 3
#'   patients with a limit of 0.35. While patients are under assessment the
#'   estimate \code{n * pi_hat} is not a whole number, and the formula of the
#'   article, which is used here, can exclude a dose earlier than Table 1: with
#'   2 DLTs in 3 patients, for example, as long as the third one has been
#'   followed for less than about 40 percent of the window.
#'
#'   Two more rules are not in the article. The exclusions for the DLTs and the
#'   responses are evaluated anew at every decision, so that a dose can become
#'   admissible again when its patients complete the assessment, whereas the
#'   program of the authors keeps them; the exclusion for the PK values is
#'   kept. And that exclusion is applied before the design explores an untried
#'   higher dose, whereas the program explores first. Both matter little.
#'
#'   Given that a DLT or a response occurs, its time has the same distribution
#'   for all the patients of a dose, set by \code{event_time},
#'   \code{late_fraction} and \code{resp_late_fraction}. Sun and Tu (2025)
#'   use uniform times, \code{event_time = "uniform"}.
#'
#'   With \code{min_completed_share = 1} and \code{accrual = "fixed"} the
#'   trials are those of \code{\link{pkboin12_simulate}} with the same seed.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(2), e2444.
#'   \doi{10.1002/pst.2444}
#'
#'   Zhou, Y., Lin, R., Lee, J. J., Li, D., Wang, L., Li, R. and Yuan, Y.
#'   (2022). TITE-BOIN12: A Bayesian phase I/II trial design to find the
#'   optimal biological dose with late-onset toxicity and efficacy. Statistics
#'   in Medicine, 41(11), 1918-1931. \doi{10.1002/sim.9337}
#'
#' @examples
#' # Scenario 5 of Sun and Tu (2025), windows of 30 and 60 days and three
#' # patients a month
#' trials <- tite_pkboin12_simulate(
#'   target = 0.35, target_resp = 0.25,
#'   p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
#'   p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
#'   pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
#'   n_cohort = 15, cohort_size = 3, window = 30, resp_window = 60,
#'   accrual_rate = 3 / 30, event_time = "uniform", n_trials = 200,
#'   seed = 123
#' )
#' trials
#' summary(trials$duration)
#'
#' @seealso \code{\link{sim_tite_pkboin12}}, \code{\link{pkboin12_simulate}},
#'   \code{\link{pkboin12_select_obd}}, \code{\link{tite_boin12_simulate}}
#'
#' @export
tite_pkboin12_simulate <- function(target, target_resp, p_true, p_resp,
                                   pk_true, pk_target, n_cohort, cohort_size,
                                   window, accrual_rate, resp_window = window,
                                   accrual = c("uniform", "exponential",
                                               "fixed"),
                                   event_time = c("weibull", "uniform"),
                                   late_fraction = 0.5,
                                   resp_late_fraction = 0.5,
                                   min_completed_share = 0.5,
                                   pending_estimate = c("conditional",
                                                        "marginal"),
                                   n_trials = 10000, start_dose = 1,
                                   n_earlystop = NULL,
                                   n_earlystop_rule = c("with_stay",
                                                        "simple"),
                                   p_saf = NULL, p_tox = NULL,
                                   cutoff_eli = 0.95, cutoff_eli_resp = 0.90,
                                   psi00 = 40, psi11 = 60,
                                   benchmark_weight = 0.5,
                                   utility_prior = c(1, 1), n_star = 6,
                                   n_explore = 9,
                                   tie_break = c("higher", "random"),
                                   pk_low = NULL, cutoff_eli_pk = 0.95,
                                   n_eli_pk = 6, pk_cv = 0.25, pk_effect = 1,
                                   resp_cor = 0, seed = 123, paired = FALSE) {

  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  pending_estimate <- match.arg(pending_estimate)
  n_earlystop_rule <- match.arg(n_earlystop_rule)
  tie_break <- match.arg(tie_break)
  set <- pkboin12_settings(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, pk_true = pk_true, pk_target = pk_target,
    n_cohort = n_cohort, cohort_size = cohort_size, n_trials = n_trials,
    start_dose = start_dose, n_earlystop = n_earlystop,
    n_earlystop_rule = n_earlystop_rule, p_saf = p_saf, p_tox = p_tox,
    cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
    psi00 = psi00, psi11 = psi11, benchmark_weight = benchmark_weight,
    utility_prior = utility_prior, n_star = n_star, n_explore = n_explore,
    tie_break = tie_break, pk_low = pk_low, cutoff_eli_pk = cutoff_eli_pk,
    n_eli_pk = n_eli_pk, pk_cv = pk_cv, pk_effect = pk_effect,
    resp_cor = resp_cor, seed = seed, paired = paired
  )
  if (!is.numeric(min_completed_share) || length(min_completed_share) != 1L ||
      !is.finite(min_completed_share) || min_completed_share < 0 ||
      min_completed_share > 1) {
    stop("'min_completed_share' must be a single number from 0 to 1",
         call. = FALSE)
  }
  boin_et_check_timing(window, resp_window, accrual_rate, late_fraction,
                       resp_late_fraction)
  par_t <- boin_et_event_params(scenario_rows(p_true), window,
                                late_fraction, event_time,
                                "p_true")
  par_e <- boin_et_event_params(scenario_rows(p_resp), resp_window,
                                resp_late_fraction,
                                event_time, "p_resp")
  timing <- list(
    pending = if (pending_estimate == "marginal") 1L else 0L,
    window = as.numeric(window),
    resp_window = as.numeric(resp_window),
    accrual_rate = as.numeric(accrual_rate),
    arrival = match(accrual, c("uniform", "exponential", "fixed")) - 1L,
    event_time = match(event_time, c("weibull", "uniform")) - 1L,
    shape_t = par_t$shape,
    scale_t = par_t$scale,
    shape_e = par_e$shape,
    scale_e = par_e$scale,
    min_completed_share = as.numeric(min_completed_share)
  )

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  res <- pkboin12_simulate_cpp(as.integer(n_trials), set$design, set$pk_part,
                               timing, paired_key = paired_key(paired))
  settings <- c(
    set$settings[!names(set$settings) %in% c("seed", "paired")],
    list(
      window = window,
      resp_window = resp_window,
      accrual_rate = accrual_rate,
      accrual = accrual,
      event_time = event_time,
      late_fraction = late_fraction,
      resp_late_fraction = resp_late_fraction,
      min_completed_share = min_completed_share,
      pending_estimate = pending_estimate,
      seed = seed,
      paired = paired
    )
  )
  pkboin12_trials(res, "TITE-PKBOIN-12", set$boundary, settings)
}
