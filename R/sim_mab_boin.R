#' Operating Characteristics of the MAB-BOIN Design
#'
#' @description
#'   Simulate trials of the multi-armed bandits backfill BOIN (MAB-BOIN) design
#'   of Kojima and Takeda (2026) under one scenario of DLT and response
#'   probabilities. The dose escalation is that of BOIN. The patients who
#'   arrive while a cohort is assessed for DLT are backfilled one by one to the
#'   safe dose chosen by a multi-armed bandit algorithm from the responses
#'   observed so far. The function selects the optimal biological dose (OBD)
#'   of each trial and summarizes how often each dose is selected, how many
#'   patients are treated and backfilled at each dose, and how long the trials
#'   last.
#'
#' @inheritParams sim_bf_boin_et
#'
#' @param target_resp
#'   Numeric scalar. Lowest response probability of interest. A dose is
#'   excluded when its response rate is likely below it.
#'
#' @param algorithm
#'   Character string. Algorithm that chooses the backfill dose:
#'   \code{"epsilon_greedy"} (the default) for the highest posterior mean of
#'   the response rate, \code{"ucb"} for the highest upper confidence bound,
#'   and \code{"thompson"} for the highest of one draw from the posterior
#'   distribution of the response rate of every candidate dose.
#'
#' @param safe_range
#'   Character string. Highest dose open to backfilling. With
#'   \code{"interim"} (the default), the rule of the article, the DLT rate at
#'   the current dose is evaluated when the patient arrives, and the highest
#'   safe dose is the current dose, the dose below it or the dose two levels
#'   below it when that rate calls for an escalation, a stay or a
#'   de-escalation. With \code{"below"}, every dose below the current dose is
#'   safe, whatever the interim DLT rate; see Details.
#'
#' @param require_response
#'   Logical scalar. Backfill only once a response has been observed at one of
#'   the safe doses. Defaults to \code{FALSE}.
#'
#' @param n_earlystop
#'   Integer scalar. Number of patients at a dose, dose escalation and
#'   backfill together, that closes it to backfilling, and that ends the trial
#'   when it is reached at the current dose and the decision would keep the
#'   trial there. Defaults to 12, the value of Kojima and Takeda (2026).
#'
#' @param cutoff_eli_resp
#'   Numeric scalar. Such a dose is excluded alone when the posterior
#'   probability that its response rate is below \code{target_resp} is above
#'   this cutoff. Defaults to 0.95.
#'
#' @param backfill_extension
#'   Numeric scalar. Time, in the unit of \code{window}, during which
#'   backfilling continues once the DLT outcomes of the last cohort are known.
#'   Defaults to 0.
#'
#' @return
#'   An object of class \code{mab_boin_oc}, which is a list with the
#'   components of the result of \code{\link{sim_bf_boin_et}}, except
#'   \code{eta1}, and with
#'   \item{design}{\code{"MAB-BOIN"}.}
#'   \item{algorithm}{The algorithm that chooses the backfill dose.}
#'
#' @details
#'   A cohort is treated at the current dose, and the next cohort starts with
#'   the first patient who arrives once the DLT window of the last patient of
#'   the cohort has ended or every patient of the cohort has had a DLT. The
#'   decision compares the DLT rate at the current dose, dose
#'   escalation and backfill together, with the boundaries \code{lambda1} and
#'   \code{lambda2} of BOIN. A patient whose assessment is still running counts
#'   by the fraction of the window followed so far, for the DLT rate and for
#'   the response rate.
#'
#'   A patient who arrives in between is backfilled at once. The candidates
#'   are the doses from the lowest dose to the highest safe dose
#'   (\code{safe_range}) that have patients, fewer than \code{n_earlystop} of
#'   them, and are not excluded. With \eqn{x_j} responses observed among an
#'   effective number of \eqn{n_j} patients at dose \eqn{j}, and a uniform
#'   prior for the response rate, the patient goes to the candidate with the
#'   highest value of
#'   \itemize{
#'     \item \code{"epsilon_greedy"}: \eqn{(x_j + 1) / (n_j + 2)}, the
#'       posterior mean;
#'     \item \code{"ucb"}: the posterior mean plus
#'       \eqn{\sqrt{\log(N) / (2 n_j)}}, where \eqn{N} is the sum of the
#'       \eqn{n_j} over the candidates (\eqn{\log(N)} counts as 0 when
#'       \eqn{N < 1}), as in the worked example of the article, whose text
#'       defines \eqn{N} as the total number of patients treated;
#'     \item \code{"thompson"}: a draw from
#'       \eqn{Beta(x_j + 1, n_j - x_j + 1)}.
#'   }
#'   Ties go to the higher dose, the values being compared after rounding to
#'   ten decimals. The article calls the first algorithm epsilon-greedy and
#'   gives it no random exploration, so there is no epsilon to set. When no
#'   dose is a candidate the patient is not enrolled.
#'
#'   Once a dose has \code{n_elimination} patients it is excluded, with every
#'   higher dose, by its DLT data, or alone by its response data, for the rest
#'   of the trial. The patients still under assessment count for this as
#'   patients without the event, so that a dose can be excluded early when the
#'   responses are assessed for a long time. The exclusions, the moves of the
#'   dose escalation past an excluded dose, the end of the trial and the
#'   selection of the OBD (the admissible dose up to the estimated MTD with the
#'   highest utility) follow \code{\link{sim_bf_boin_et}}, whose engine the
#'   function uses; the article does not describe them in full. There are two
#'   points to note:
#'   \itemize{
#'     \item When the decision is to escalate, no higher dose is admissible and
#'       the response data exclude the current dose, the trial stops, because
#'       the exclusion is meant to keep patients away from such a dose. This
#'       gives one more \code{stop_reason},
#'       \code{"no_higher_admissible_dose"}. \code{\link{sim_bf_boin_et}}
#'       stays at the dose, as the 'bfboinet' package does.
#'     \item The OBD is selected from the outcomes known at the last decision,
#'       as in 'bfboinet'. The article selects it at the end of the trial. The
#'       DLTs and responses that come after the last decision do not count here,
#'       which matters most when the responses are assessed for a long time.
#'   }
#'
#'   The article states the rule of \code{safe_range = "interim"} and applies
#'   it in its worked example, where patients are backfilled at the current
#'   dose and before any response has been observed. Its tables of operating
#'   characteristics, however, are reproduced with \code{safe_range =
#'   "below"}, \code{require_response = TRUE} and \code{backfill_extension =
#'   100}, the rules of the 'bfboinet' package for the backfill doses, and not
#'   with the defaults. \code{inst/reproduce/reproduce_Kojima2026.R} makes the
#'   comparison.
#'
#'   The article has a fourth algorithm, Thompson sampling from a logistic
#'   model of the response rate with a quadratic term. It is not available
#'   here, because the article and its supplement give the form of the prior
#'   distribution of the model, a multivariate normal one, but neither its
#'   parameters nor the method of sampling. The article found no clear gain
#'   from it.
#'
#' @references
#'   Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
#'   optimal interval design. Journal of Biopharmaceutical Statistics, 36(6),
#'   1699-1712. \doi{10.1080/10543406.2025.2602463}
#'
#'   Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
#'   Bayesian optimal interval design using efficacy and toxicity outcomes for
#'   dose optimization. Pharmaceutical Statistics, 24, e2470.
#'   \doi{10.1002/pst.2470}
#'
#' @examples
#' # Scenario 2 of Kojima and Takeda (2026): windows of 30 and 45 days, one
#' # patient every ten days
#' oc <- sim_mab_boin(
#'   target = 0.30, target_resp = 0.25,
#'   p_true = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
#'   p_resp = c(0.05, 0.25, 0.50, 0.45, 0.40, 0.35),
#'   n_cohort = 12, cohort_size = 3, window = 30, resp_window = 45,
#'   accrual_rate = 1 / 10, algorithm = "ucb", n_trials = 300, seed = 123
#' )
#' oc
#'
#' @seealso \code{\link{sim_mab_boin_multi}}, \code{\link{mab_boin_next}},
#'   \code{\link{sim_bf_boin_et}}
#' @export
sim_mab_boin <- function(target, target_resp, p_true, p_resp, n_cohort,
                         cohort_size, window, accrual_rate,
                         resp_window = window,
                         algorithm = c("epsilon_greedy", "ucb", "thompson"),
                         safe_range = c("interim", "below"),
                         require_response = FALSE,
                         accrual = c("uniform", "exponential", "fixed"),
                         event_time = c("weibull", "uniform"),
                         late_fraction = 0.5, resp_late_fraction = 0.5,
                         resp_cor = 0.2, n_trials = 10000, start_dose = 1,
                         n_earlystop = 12, n_elimination = 6,
                         p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                         cutoff_eli_resp = 0.95, psi00 = 40, psi11 = 60,
                         psi_resp_no_dlt = 100, psi_dlt_no_resp = 0,
                         backfill_extension = 0, keep_trials = FALSE,
                         verbose = FALSE, seed = 123, paired = FALSE) {

  call_expr <- match.call()
  algorithm <- match.arg(algorithm)
  safe_range <- match.arg(safe_range)
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  check_flag(require_response, "require_response")
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")

  bounds <- bf_boin_et_check_design(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, p_saf = p_saf, p_tox = p_tox, p_saf_resp = NULL,
    psi00 = psi00, psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
    psi_dlt_no_resp = psi_dlt_no_resp
  )
  n_doses <- length(p_true)
  check_count(n_cohort, "n_cohort", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(start_dose, "start_dose", 1L)
  if (start_dose > n_doses) {
    stop("'start_dose' must not exceed the number of doses in 'p_true'",
         call. = FALSE)
  }
  check_count(n_earlystop, "n_earlystop", 1L)
  check_count(n_elimination, "n_elimination", 1L)
  if (!is.numeric(backfill_extension) || length(backfill_extension) != 1L ||
      !is.finite(backfill_extension) || backfill_extension < 0) {
    stop("'backfill_extension' must be a single non-negative number",
         call. = FALSE)
  }
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  check_scalar_prob(resp_cor, "resp_cor", lower = -1, upper = 1)
  boin_et_check_timing(window, resp_window, accrual_rate, late_fraction,
                       resp_late_fraction)
  par_t <- boin_et_event_params(scenario_rows(p_true), window,
                                late_fraction, event_time,
                                "p_true")
  par_e <- boin_et_event_params(scenario_rows(p_resp), resp_window,
                                resp_late_fraction,
                                event_time, "p_resp")

  cohort_size_vec <- expand_cohort_size(cohort_size, n_cohort)
  max_total_pts <- sum(cohort_size_vec)
  max_n <- max_total_pts + n_earlystop
  adm <- boin_et_admissible_table(target, target_resp, cutoff_eli,
                                  cutoff_eli_resp, max_n)

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  if (verbose) message("Simulating ", n_trials, " trials ...")

  res <- mab_boin_simulate_cpp(
    n_trials = as.integer(n_trials),
    p_true = scenario_rows(p_true),
    p_resp = scenario_rows(p_resp),
    resp_cor = as.numeric(resp_cor),
    cohort_size = cohort_size_vec,
    start_dose = as.integer(start_dose),
    lambda1 = bounds$lambda1,
    lambda2 = bounds$lambda2,
    algorithm = match(algorithm, mab_boin_algorithms()) - 1L,
    interim_range = safe_range == "interim",
    require_response = require_response,
    n_elimination = as.integer(n_elimination),
    n_earlystop = as.integer(n_earlystop),
    extension = as.numeric(backfill_extension),
    tox_ok = as.integer(adm$tox_ok),
    resp_ok = as.integer(adm$resp_ok),
    max_n = as.integer(max_n),
    target = as.numeric(target),
    psi00 = as.numeric(psi00),
    psi01 = as.numeric(psi_dlt_no_resp),
    psi10 = as.numeric(psi_resp_no_dlt),
    psi11 = as.numeric(psi11),
    window = as.numeric(window),
    resp_window = as.numeric(resp_window),
    accrual_rate = as.numeric(accrual_rate),
    arrival = match(accrual, c("uniform", "exponential", "fixed")) - 1L,
    event_time = match(event_time, c("weibull", "uniform")) - 1L,
    shape_t = par_t$shape,
    scale_t = par_t$scale,
    shape_e = par_e$shape,
    scale_e = par_e$scale,
    paired_key = paired_key(paired)
  )

  found <- bf_boin_et_summarize(res, mab = TRUE)

  out <- c(list(
    design = "MAB-BOIN",
    algorithm = algorithm,
    target = target,
    target_resp = target_resp,
    p_true = p_true,
    p_resp = p_resp,
    n_doses = n_doses,
    n_trials = n_trials,
    lambda1 = bounds$lambda1,
    lambda2 = bounds$lambda2
  ), found$summary, list(
    settings = list(
      target = target, target_resp = target_resp, p_true = p_true,
      p_resp = p_resp, n_cohort = n_cohort, cohort_size = cohort_size_vec,
      window = window, resp_window = resp_window,
      accrual_rate = accrual_rate, algorithm = algorithm,
      safe_range = safe_range, require_response = require_response,
      accrual = accrual, event_time = event_time,
      late_fraction = late_fraction, resp_late_fraction = resp_late_fraction,
      resp_cor = resp_cor, n_trials = n_trials, start_dose = start_dose,
      n_earlystop = n_earlystop, n_elimination = n_elimination,
      p_saf = bounds$p_saf, p_tox = bounds$p_tox, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00, psi11 = psi11,
      psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp,
      backfill_extension = backfill_extension,
      max_total_pts = max_total_pts, seed = seed, paired = paired
    ),
    call = call_expr
  ))
  if (keep_trials) out$trials <- found$trials

  structure(out, class = "mab_boin_oc")
}
