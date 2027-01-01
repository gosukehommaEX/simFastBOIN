#' Operating Characteristics of the BOIN-MC Design
#'
#' @description
#'   Simulate trials of the BOIN-MC design of Takeda and Kojima (2026) under
#'   one scenario of DLT and response probabilities. The design looks for the
#'   optimal biological dose (OBD) of a drug A alone and then, in the same
#'   trial, together with a drug B, by running the backfill design BF-BOIN-ET
#'   in a sequence of subtrials of the dose matrix.
#'
#' @inheritParams sim_bf_boin_et
#'
#' @param target_resp
#'   Numeric scalar. Lowest response probability of interest of drug A alone.
#'   A dose is excluded when its response rate is likely below it, and the
#'   backfill doses start from the lowest dose whose response rate reaches the
#'   boundary \code{eta1} derived from it.
#'
#' @param p_true
#'   Numeric matrix. True DLT probabilities, with one row per level of drug A
#'   and one column per level of drug B. The first column is drug A alone, so
#'   that at least two columns and two rows are needed.
#'
#' @param p_resp
#'   Numeric matrix of the size of \code{p_true}. True response probabilities.
#'
#' @param n_cohort
#'   Integer scalar. Maximum number of escalation cohorts in a subtrial.
#'
#' @param target_resp_comb
#'   Numeric scalar. The same as \code{target_resp} for the combinations.
#'   Defaults to \code{target_resp}.
#'
#' @param backfill
#'   Logical scalar. Backfill patients (\code{TRUE}, the default, the
#'   BOIN-MC-1 design of the article) or turn away the patients who arrive
#'   while a cohort is observed (\code{FALSE}, BOIN-MC-2).
#'
#' @param comb_start
#'   Character scalar. Level of drug A at which the combination starts:
#'   \code{"obd"} (the default) for the OBD of drug A alone, or the level below
#'   it when the OBD is the MTD, or \code{"lowest"} for the lowest level.
#'
#' @param p_saf_resp_comb
#'   Numeric scalar or \code{NULL}. The same as \code{p_saf_resp} for the
#'   combinations. Defaults to \code{0.6 * target_resp_comb}.
#'
#' @param cutoff_eli_resp
#'   Numeric scalar. A dose with \code{n_elimination} patients or more is
#'   excluded alone when the posterior probability that its response rate is
#'   below \code{target_resp} (\code{target_resp_comb} for a combination) is
#'   above this cutoff. Defaults to 0.95, the example of Takeda and Kojima
#'   (2026).
#'
#' @param backfill_extension
#'   Numeric scalar. Time, in the unit of \code{window}, during which
#'   backfilling continues in a subtrial once the DLT outcomes of its last
#'   cohort are known. Defaults to four times \code{window}, as in the program
#'   of the authors.
#'
#' @param boinmc_compatible
#'   Logical scalar. Follow the program of Takeda and Kojima, with which the
#'   tables of the article were made, where it departs from the article, see
#'   Details. Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{boin_mc_oc}, which is a list with components
#'   \item{design}{\code{"BOIN-MC"}, or \code{"BOIN-MC without backfill"}.}
#'   \item{target, target_resp, target_resp_comb, p_true, p_resp}{The targets
#'     and the scenario.}
#'   \item{n_rows, n_cols, n_trials}{Numbers of levels of drug A and of drug B,
#'     the latter including drug A alone, and of simulated trials.}
#'   \item{lambda1, lambda2, eta1, eta1_comb}{The escalation and de-escalation
#'     boundaries of the DLT rate, and the boundaries of the response rate of
#'     drug A alone and of the combinations.}
#'   \item{sel_percent}{Matrix of the percentages of trials selecting each
#'     combination as the OBD.}
#'   \item{percent_no_obd}{Percentage of trials selecting none.}
#'   \item{n_pts_dose, n_bf_dose, n_tox_dose, n_resp_dose}{Matrices of the
#'     average numbers of patients, of backfilled patients among them, of DLTs
#'     and of responses.}
#'   \item{total_n_pts, total_n_bf, total_n_tox, total_n_resp}{Their averages
#'     per trial.}
#'   \item{duration, duration_mono}{Average duration of the trial and of its
#'     part with drug A alone. A subtrial starts when the last patient of the
#'     previous one has finished both assessments.}
#'   \item{mean_subtrials}{Average number of subtrials.}
#'   \item{mono_mtd_percent, mono_obd_percent}{Percentages of trials in which
#'     each level of drug A is the MTD and the OBD after the first subtrial,
#'     which decide where the combination starts.}
#'   \item{true_obd}{Matrix with the levels of the combinations of the highest
#'     true utility among those with a DLT probability of at most
#'     \code{target}. Level 0 of drug B is drug A alone.}
#'   \item{pct_true_obd_selected, pct_patients_true_obd}{Percentage of trials
#'     selecting such a combination, and of patients treated there.}
#'   \item{overdose}{List with the combinations above \code{target} and the
#'     percentages of trials selecting them and of patients treated there.}
#'   \item{stop_reason_percent}{Percentage of trials ending for each reason, see
#'     Details.}
#'   \item{settings}{List of the design parameters.}
#'   \item{call}{The matched call.}
#'   \item{trials}{When \code{keep_trials} is \code{TRUE}, a list with the
#'     arrays \code{n_pts}, \code{n_bf}, \code{n_tox} and \code{n_resp} (trial
#'     by level of drug A by level of drug B), and the vectors
#'     \code{mono_mtd}, \code{mono_obd}, \code{start} (level of drug A at
#'     which the combination starts), \code{step}, \code{n_subtrials},
#'     \code{stop_reason}, \code{obd_a}, \code{obd_b}, \code{duration_mono} and
#'     \code{duration}.}
#'
#' @details
#'   \strong{Subtrials.} The levels of drug A are A1, A2, ... and those of drug
#'   B are B0 (drug A alone), B1, ..., BM. Every subtrial runs along a path on
#'   which the DLT probability increases, with the rules of
#'   \code{\link{sim_bf_boin_et}}, its own cohorts and no data of the other
#'   subtrials.
#'   \enumerate{
#'     \item Drug A alone, from A1B0. The MTD is the tried dose whose DLT rate,
#'       made monotone, is closest to \code{target}, and the OBD is the dose up
#'       to it with the highest utility.
#'     \item From (A*, B1) to (A*, BM), then with BM up to the MTD of drug A
#'       alone. A* is the OBD of drug A alone when it is below the MTD, the
#'       level below it when it is the MTD, and A1 when there is none below.
#'     \item When the DLT rate at (A*, B1) is at most \code{lambda1}, at every
#'       level B(M-1), ..., B1 of drug B with a DLT rate of at most
#'       \code{lambda1} at A*, the levels of drug A above A* up to the MTD.
#'       Otherwise B1 to BM at the level of drug A below A*, and at still lower
#'       levels as long as the DLT rate with B1 is above \code{lambda1}. A
#'       level of drug B without patients at A*, which can happen when the
#'       second subtrial ends early, has no DLT rate and is passed over.
#'   }
#'   \code{\link{boin_mc_next_subtrial}} gives the next subtrial of a trial. At
#'   the end \code{\link{boin_mc_select_obd}} selects the OBD, a combination or
#'   a dose of drug A alone, from the data of all subtrials.
#'
#'   A subtrial takes at most \code{n_cohort} cohorts, and a dose or
#'   combination takes no more backfilled patients once it has
#'   \code{n_earlystop} patients. The outcomes used after a subtrial are the
#'   final ones of all its patients.
#'
#'   Within a subtrial, patients still under assessment count as patients
#'   without the event when a dose is excluded, see
#'   \code{\link{sim_bf_boin_et}}. A subtrial ends when the decision is to
#'   escalate, no higher dose of its path is admissible and the response data
#'   exclude the current one, and it goes to the highest admissible lower dose
#'   when the DLT data exclude the current one. The article does not describe
#'   these cases; with \code{boinmc_compatible = TRUE} the next cohort stays at
#'   the dose, as in the program of the authors.
#'
#'   The isotonic regression behind the final selection gives every
#'   combination the same weight, as
#'   \code{\link{boin_mc_select_obd}} describes; the functions for the BOIN
#'   design of combinations, such as \code{\link{comb_boin_select_mtd}}, weight
#'   the combinations by their numbers of patients.
#'
#'   \strong{End of a trial.} The reasons are \code{"no_monotherapy_obd"}, when
#'   the first subtrial gives no OBD, which also selects none at the end,
#'   \code{"combinations_excluded"}, when every combination of the second
#'   subtrial is excluded, and \code{"completed"}. The article says that a
#'   trial ends when all doses of a subtrial are excluded, but not whether this
#'   holds for the later subtrials; here, as in the program of the authors, the
#'   sequence goes on after a later subtrial, and the OBD is selected from the
#'   data collected.
#'
#'   \strong{Differences from the program of the authors.} The rules above
#'   follow the article. With \code{boinmc_compatible = TRUE} the trials follow
#'   the program published by Takeda and Kojima
#'   (\url{https://github.com/masahikoji/BOIN-MC}) instead:
#'   \itemize{
#'     \item After a subtrial, the outcomes known at its last decision are used,
#'       and patients still under assessment count as patients without the
#'       event.
#'     \item A dose is excluded for its response data when the response rate is
#'       likely below \code{p_saf_resp} (\code{p_saf_resp_comb}), not below
#'       \code{target_resp} (\code{target_resp_comb}).
#'     \item The MTD of drug A alone is chosen by the rule of the BOIN design.
#'       When the DLT data exclude the lowest combination of the second
#'       subtrial by this rule, the trial ends.
#'     \item When the MTD of drug A alone is the lowest dose, the second
#'       subtrial has the combination (A1, BM) twice in a row, and only the
#'       data of its second entry are kept.
#'     \item The third step ends at the first level of drug B with a DLT rate
#'       above \code{lambda1}.
#'     \item From the second backfilled patient after a decision on, the
#'       response rates behind the choice of the dose divide by the effective
#'       number of patients of the highest tried dose at that decision, instead
#'       of that of each dose.
#'     \item At the end, combinations without patients below the first one tried
#'       at a level of drug B take its DLT rate, and a combination whose DLT
#'       data are unacceptable gets a rate of 0.999, with every combination
#'       above it, before the isotonic regression. The MTDC is chosen among the
#'       combinations with patients, the response data exclude no combination,
#'       and ties go to the highest levels.
#'   }
#'   One point of that program is not followed: it selects the MTD and the OBD
#'   of drug A alone by separate regressions, so that the OBD can be above the
#'   MTD in a few trials. The OBD is kept at or below the MTD here, as in the
#'   article.
#'
#'   The published tables were moreover made with settings that differ from
#'   those stated in the article: \code{target_resp_comb = 0.60},
#'   \code{cutoff_eli_resp = 0.90} and 14 patients per 28 days, not one per 14
#'   days, and the duration without backfilling is not simulated. See
#'   \code{inst/reproduce/reproduce_TakedaKojima2026.R}.
#'
#' @references
#'   Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design for
#'   monotherapy and combination therapy. Statistical Methods in Medical
#'   Research, 35(12), 2597-2614. \doi{10.1177/09622802261488216}
#'
#'   Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A Backfill
#'   Bayesian Optimal Interval Design Using Efficacy and Toxicity Outcomes for
#'   Dose Optimization. Pharmaceutical Statistics, 24(2), e2470.
#'   \doi{10.1002/pst.2470}
#'
#' @examples
#' # Scenario 1 of Takeda and Kojima (2026): five levels of drug A, alone (B0)
#' # and with two levels of drug B
#' p_true <- cbind(B0 = c(0.01, 0.04, 0.11, 0.15, 0.30),
#'                 B1 = c(0.05, 0.10, 0.15, 0.30, 0.45),
#'                 B2 = c(0.07, 0.13, 0.30, 0.45, 0.55))
#' p_resp <- cbind(B0 = c(0.10, 0.20, 0.30, 0.40, 0.60),
#'                 B1 = c(0.20, 0.30, 0.40, 0.60, 0.65),
#'                 B2 = c(0.30, 0.40, 0.60, 0.65, 0.70))
#' oc <- sim_boin_mc(target = 0.30, target_resp = 0.25, p_true = p_true,
#'                   p_resp = p_resp, n_cohort = 10, cohort_size = 3,
#'                   window = 1, resp_window = 2, accrual_rate = 2,
#'                   n_trials = 200, seed = 1)
#' oc
#'
#' @seealso \code{\link{sim_boin_mc_multi}},
#'   \code{\link{boin_mc_next_subtrial}},
#'   \code{\link{boin_mc_select_obd}}, \code{\link{sim_bf_boin_et}}
#'
#' @export
sim_boin_mc <- function(target, target_resp, p_true, p_resp, n_cohort,
                        cohort_size, window, accrual_rate,
                        target_resp_comb = target_resp,
                        resp_window = window, backfill = TRUE,
                        comb_start = c("obd", "lowest"),
                        accrual = c("uniform", "exponential", "fixed"),
                        event_time = c("weibull", "uniform"),
                        late_fraction = 0.5, resp_late_fraction = 0.5,
                        resp_cor = 0.2, n_trials = 10000, n_earlystop = 12,
                        n_elimination = 6, p_saf = NULL, p_tox = NULL,
                        p_saf_resp = NULL, p_saf_resp_comb = NULL,
                        cutoff_eli = 0.95, cutoff_eli_resp = 0.95,
                        psi00 = 40, psi11 = 60, psi_resp_no_dlt = 100,
                        psi_dlt_no_resp = 0,
                        backfill_extension = 4 * window,
                        boinmc_compatible = FALSE, keep_trials = FALSE,
                        verbose = FALSE, seed = 123, paired = FALSE) {

  call_expr <- match.call()
  comb_start <- match.arg(comb_start)
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  check_flag(backfill, "backfill")
  check_flag(boinmc_compatible, "boinmc_compatible")
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")

  check_p_true_matrix(p_true)
  check_p_resp_matrix(p_resp, p_true)
  n_rows <- nrow(p_true)
  n_cols <- ncol(p_true)
  if (n_rows < 2L || n_cols < 2L) {
    stop("'p_true' needs at least two levels of drug A, and a column for ",
         "drug A alone and at least one for a level of drug B", call. = FALSE)
  }
  check_count(n_cohort, "n_cohort", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(n_earlystop, "n_earlystop", 1L)
  boin_et_check_timing(window, resp_window, accrual_rate, late_fraction,
                       resp_late_fraction)
  if (!is.numeric(backfill_extension) || length(backfill_extension) != 1L ||
      !is.finite(backfill_extension) || backfill_extension < 0) {
    stop("'backfill_extension' must be a single non-negative number",
         call. = FALSE)
  }
  check_scalar_prob(resp_cor, "resp_cor", lower = -1, upper = 1)
  cohort_size_vec <- expand_cohort_size(cohort_size, n_cohort)
  set <- boin_mc_rules(
    target = target, target_resp = target_resp,
    target_resp_comb = target_resp_comb, p_saf = p_saf, p_tox = p_tox,
    p_saf_resp = p_saf_resp, p_saf_resp_comb = p_saf_resp_comb,
    cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
    n_elimination = n_elimination, comb_start = comb_start, psi00 = psi00,
    psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
    psi_dlt_no_resp = psi_dlt_no_resp, boinmc_compatible = boinmc_compatible,
    max_n = sum(cohort_size_vec) + n_earlystop
  )
  bounds <- set$bounds
  par_t <- boin_et_event_params(scenario_rows(p_true), window, late_fraction,
                                event_time, "p_true")
  par_e <- boin_et_event_params(scenario_rows(p_resp), resp_window,
                                resp_late_fraction, event_time, "p_resp")

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  if (verbose) message("Simulating ", n_trials, " trials ...")

  res <- boin_mc_simulate_cpp(
    n_trials = as.integer(n_trials),
    rules = set$rules,
    design = list(
      n_rows = n_rows, n_cols = n_cols, p_true = scenario_rows(p_true),
      p_resp = scenario_rows(p_resp), eta1_mono = bounds$eta1,
      eta1_comb = bounds$eta1_comb, resp_cor = as.numeric(resp_cor),
      cohort_size = cohort_size_vec, n_earlystop = as.integer(n_earlystop),
      backfill_extension = as.numeric(backfill_extension), backfill = backfill
    ),
    timing = list(
      window = as.numeric(window), resp_window = as.numeric(resp_window),
      accrual_rate = as.numeric(accrual_rate),
      arrival = match(accrual, c("uniform", "exponential", "fixed")) - 1L,
      event_time = match(event_time, c("weibull", "uniform")) - 1L,
      shape_t = par_t$shape, scale_t = par_t$scale, shape_e = par_e$shape,
      scale_e = par_e$scale
    ),
    paired_key = paired_key(paired)
  )
  selection <- boin_mc_select_cpp(
    n_pts = res$n_pts, n_tox = res$n_tox, n_resp = res$n_resp,
    early_stop = res$mono_obd == 0L, rules = set$rules
  )
  if (selection$not_converged > 0L) {
    warning("the isotonic estimates of ", selection$not_converged,
            " trial(s) did not converge", call. = FALSE)
  }

  settings <- list(
    target = target, target_resp = target_resp,
    target_resp_comb = target_resp_comb, p_true = p_true, p_resp = p_resp,
    n_cohort = n_cohort, cohort_size = cohort_size_vec, window = window,
    accrual_rate = accrual_rate, resp_window = resp_window,
    backfill = backfill, comb_start = comb_start, accrual = accrual,
    event_time = event_time, late_fraction = late_fraction,
    resp_late_fraction = resp_late_fraction, resp_cor = resp_cor,
    n_trials = n_trials, n_earlystop = n_earlystop,
    n_elimination = n_elimination, p_saf = bounds$p_saf,
    p_tox = bounds$p_tox, p_saf_resp = bounds$p_saf_resp,
    p_saf_resp_comb = bounds$p_saf_resp_comb, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00, psi11 = psi11,
    psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp,
    backfill_extension = backfill_extension,
    boinmc_compatible = boinmc_compatible, seed = seed, paired = paired
  )
  boin_mc_summarize(res, selection, bounds, settings, keep_trials, call_expr)
}
