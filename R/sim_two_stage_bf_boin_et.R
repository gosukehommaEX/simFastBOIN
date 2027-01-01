#' Operating Characteristics of the Two-Stage BF-BOIN-ET Design
#'
#' @description
#'   Simulate trials of the seamless two-stage phase I/II design with backfill
#'   and joint monitoring of Takeda et al. (2026) under one scenario of DLT
#'   and response probabilities. Stage 1 finds two candidate doses with the
#'   dose escalation and backfilling of BF-BOIN-ET. Stage 2 treats more
#'   patients at these doses, stops them for futility or for efficacy, and
#'   selects the optimal biological dose (OBD), which the article calls the
#'   optimal dose.
#'
#' @inheritParams sim_bf_boin_et
#'
#' @param target_resp
#'   Numeric scalar. Minimum response probability required. The backfill doses
#'   start from the lowest dose whose response rate reaches the boundary
#'   \code{eta1} derived from it.
#'
#' @param boundary
#'   The stopping boundaries of Stage 2: the result of
#'   \code{\link{two_stage_boundary}}, or a data frame with its columns
#'   \code{n}, \code{futility_resp}, \code{futility_tox}, \code{efficacy_resp}
#'   and \code{efficacy_tox}, one row per look.
#'
#' @param n_escalation
#'   Integer scalar. Maximum number of patients in the escalation cohorts of
#'   Stage 1. Defaults to 36.
#'
#' @param cohort_size
#'   Integer scalar. Number of patients in an escalation cohort. Defaults to
#'   3. A cohort is smaller when fewer patients are missing to
#'   \code{n_earlystop} at the dose or to \code{n_escalation}.
#'
#' @param resp_cor
#'   Numeric scalar strictly between -1 and 1. Correlation of the Gaussian
#'   copula that links the time to DLT and the time to response of a patient.
#'   Defaults to 0, the main setting of Takeda et al. (2026), who used 0.2 in
#'   a sensitivity analysis.
#'
#' @param n_earlystop
#'   Integer scalar. Maximum number of patients at a dose in Stage 1, dose
#'   escalation and backfill together. It must be below the number of patients
#'   at the first look of \code{boundary}. Defaults to 12.
#'
#' @param n_elimination
#'   Integer scalar. Number of patients a dose needs before it can be
#'   excluded in Stage 1. Defaults to 6.
#'
#' @param backfill
#'   Character scalar. Dose of a backfilled patient among the backfill doses
#'   with room: the one with the highest utility (\code{"utility"}, the
#'   default, the Proposed-U design of the article) or one chosen with equal
#'   probability (\code{"equal"}, the Proposed-E design).
#'
#' @param backfill_extension
#'   Numeric scalar. Time, in the unit of \code{window}, during which
#'   backfilling may continue after the end of the escalation. Defaults to 0,
#'   as in the simulations of the article, which allows it to continue.
#'
#' @param n_candidates
#'   Integer scalar of at least 2. Number of doses taken to Stage 2: the
#'   estimated MTD and the doses below it with the highest utilities. Defaults
#'   to 2.
#'
#' @param bfboinet_compatible
#'   Logical scalar. Follow \code{get.oc.backboinet_rp2()} of the 'bfboinet'
#'   package, with which the tables of the article were made, where it departs
#'   from the article, see Details. Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{two_stage_bf_boin_et_oc}, which is a list with
#'   components
#'   \item{design}{\code{"Two-stage BF-BOIN-ET"}.}
#'   \item{target, target_resp, p_true, p_resp}{The targets and the scenario.}
#'   \item{n_doses, n_trials}{Numbers of doses and of simulated trials.}
#'   \item{lambda1, lambda2, eta1}{The escalation and de-escalation boundaries
#'     of the DLT rate and the boundary of the response rate in Stage 1.}
#'   \item{boundary}{Data frame of the stopping boundaries of Stage 2.}
#'   \item{sel_percent}{Percentage of trials selecting each dose as the OBD.}
#'   \item{claim_percent}{Percentage of trials selecting each dose as the OBD
#'     and claiming its efficacy.}
#'   \item{percent_no_obd}{Percentage of trials selecting no OBD.}
#'   \item{candidate_percent}{Percentage of trials taking each dose to
#'     Stage 2.}
#'   \item{n_pts_dose}{Average number of patients treated at each dose in both
#'     stages.}
#'   \item{n_stage1_dose, n_bf_dose, n_stage2_dose}{Average numbers of patients
#'     treated in Stage 1, of backfilled patients among them, and of patients
#'     treated in Stage 2 at each dose.}
#'   \item{n_tox_dose, n_resp_dose}{Average numbers of DLTs and responses at
#'     each dose in both stages.}
#'   \item{total_n_pts, total_n_stage1, total_n_bf, total_n_stage2,
#'     total_n_tox, total_n_resp}{Their averages per trial.}
#'   \item{duration, duration_stage1, duration_stage2}{Average durations of the
#'     trial and of its stages. A stage ends when the last of its patients has
#'     finished both assessments.}
#'   \item{stop_reason_percent}{Percentage of trials ending the escalation for
#'     each reason, see Details.}
#'   \item{outcome_percent}{Percentage of trials with each outcome of Stage 2,
#'     see Details.}
#'   \item{settings}{List of the design parameters.}
#'   \item{call}{The matched call.}
#'   \item{trials}{When \code{keep_trials} is \code{TRUE}, a list with the
#'     matrices \code{n_stage1}, \code{n_bf}, \code{n_stage2},
#'     \code{n_tox_stage1}, \code{n_resp_stage1}, \code{n_tox}, \code{n_resp},
#'     \code{candidate}, \code{futility_look} and \code{efficacy_look} (one row
#'     per trial; the last two hold the look at which a dose crossed the
#'     boundary, or 0), and the vectors \code{stop_reason}, \code{outcome},
#'     \code{looks_used}, \code{mtd_stage1}, \code{obd} (\code{NA} when none),
#'     \code{claim}, \code{duration_stage1} and \code{duration}.}
#'
#' @details
#'   \strong{Stage 1.} A cohort is treated at the current dose. The next
#'   cohort starts with the first patient who arrives once the DLT window of its
#'   last patient has ended or all its patients have had a DLT. The patients who
#'   arrive in between are backfilled one by one,
#'   when the current dose is not the lowest, to a backfill dose with fewer
#'   than \code{n_earlystop} patients. The rates count a patient still under
#'   assessment by the fraction of the window followed. The trial escalates
#'   when the DLT rate at the current dose is at most \code{lambda1},
#'   de-escalates when it is above \code{lambda2} (except after 1 DLT in 3
#'   patients) and stays otherwise. The backfill doses are those from the
#'   lowest dose whose response rate is at least \code{eta1} up to the current
#'   dose (escalation), the dose below it (stay) or two doses below it
#'   (de-escalation). A dose with \code{n_elimination} patients is excluded
#'   for good, together with every higher dose, when the posterior probability
#'   of a DLT rate above \code{target} exceeds \code{cutoff_eli}, where the
#'   patients still under assessment count as patients without a DLT.
#'
#'   The escalation ends for one of these reasons (\code{stop_reason}):
#'   \code{"no_admissible_dose"} when every dose is excluded, which also ends
#'   the trial, \code{"n_escalation"} when the maximum number of patients has
#'   been treated in the escalation cohorts, or \code{"n_earlystop"} when the
#'   dose of the next cohort already has \code{n_earlystop} patients.
#'
#'   \strong{Stage 2.} Once all outcomes of Stage 1 are known, the MTD is
#'   estimated as in BOIN, and the dose below it with the highest utility
#'   (ties to the higher dose) is the second candidate. Before each look
#'   patients are randomized to the candidate doses until every one has the
#'   number of patients of the look, both stages together. When all outcomes
#'   are known, a dose that crosses a futility boundary takes no more
#'   patients. The trial ends when all have done so, without an OBD, or when a
#'   dose crosses the efficacy boundary and has a higher utility than the
#'   other doses still studied; this dose is the OBD. Otherwise the OBD is
#'   the candidate dose with the highest utility at the last look (ties to
#'   the lower dose), even if it crossed no efficacy boundary or was stopped
#'   for futility earlier, and \code{claim_percent} tells how often its
#'   efficacy was claimed. The outcomes of Stage 2 are \code{"no_stage2"},
#'   \code{"futility"}, \code{"efficacy"} and \code{"completed"}.
#'
#'   \strong{Differences from the article.} The rules above follow Section 2.1.3
#'   of the article, except for these four, which are those of version 1.1.0 of
#'   the 'bfboinet' package:
#'   \itemize{
#'     \item One DLT in 3 patients never leads to a de-escalation. In the
#'       article every DLT rate above \code{lambda2} does. The two rules differ
#'       for a \code{target} of about 0.28 and below, where 1 / 3 is above
#'       \code{lambda2}.
#'     \item When the dose with the highest utility has \code{n_earlystop}
#'       patients, the patients are backfilled to the open dose with the next
#'       highest utility. In the article the backfilling stops.
#'     \item The escalation ends as soon as the dose of the next cohort has
#'       \code{n_earlystop} patients. In the article it ends when the current
#'       dose has them and is recommended again, and nothing is said about a
#'       return to another dose with that many patients.
#'     \item The article does not say how the patients still under assessment
#'       count when a dose is excluded.
#'   }
#'
#'   \strong{Differences from the 'bfboinet' package.} With
#'   \code{bfboinet_compatible = TRUE} the trials follow
#'   \code{bfboinet::get.oc.backboinet_rp2()} in these points as well:
#'   \itemize{
#'     \item The candidate doses are chosen with the outcomes known at the last
#'       decision of Stage 1, although the trial waits for the others.
#'     \item For the second candidate, the DLT rates behind the utilities are
#'       made monotone over the doses below the MTD only, without the rate of
#'       the MTD, and a dose with fewer than \code{n_elimination} patients is
#'       left out as well when its DLT data meet the exclusion rule.
#'     \item With \code{backfill = "equal"} and only one dose \eqn{j} left to
#'       choose, the dose is drawn from 1, ..., \eqn{j}, because of the
#'       behavior of \code{\link{sample}} with a single number.
#'     \item At the looks before the last one, the DLT rates behind the
#'       utilities are made monotone over all doses, with a rate of 0 at the
#'       doses never tried, which can lower the rates of the candidate doses.
#'     \item A dose may stop the trial for efficacy when its utility equals
#'       that of the other dose.
#'     \item The first patient backfilled after each decision is assigned by
#'       the rates at that decision.
#'     \item The candidate doses are filled one after the other, the first
#'       patient of the second dose arriving with the last of the first dose.
#'     \item The escalation ends only when the escalation cohorts have exactly
#'       \code{n_escalation} patients. It also ends when the trial would
#'       escalate from an excluded highest dose (\code{"top_dose_excluded"}),
#'       and an escalation from another excluded dose stays there.
#'   }
#'   In both cases the utilities are compared after rounding to ten decimals,
#'   as in \code{\link{sim_bf_boin_et}}.
#'
#' @references
#'   Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
#'   two-stage phase I/II trial design with backfill and joint monitoring for
#'   dose optimization. Pharmaceutical Statistics, 25, e70092.
#'   \doi{10.1002/pst.70092}
#'
#' @examples
#' # Scenario 4 of Takeda et al. (2026), with looks at 18 to 36 patients
#' boundary <- two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#' oc <- sim_two_stage_bf_boin_et(
#'   target = 0.30, target_resp = 0.25,
#'   p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
#'   p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
#'   boundary = boundary, window = 1, accrual_rate = 3,
#'   n_trials = 300, seed = 123
#' )
#' oc
#'
#' @seealso \code{\link{two_stage_bf_boin_et_next}},
#'   \code{\link{two_stage_boundary}},
#'   \code{\link{sim_two_stage_bf_boin_et_multi}}, \code{\link{sim_bf_boin_et}}
#' @export
sim_two_stage_bf_boin_et <- function(target, target_resp, p_true, p_resp,
                                     boundary, window, accrual_rate,
                                     n_escalation = 36, cohort_size = 3,
                                     resp_window = window,
                                     accrual = c("uniform", "exponential",
                                                 "fixed"),
                                     event_time = c("weibull", "uniform"),
                                     late_fraction = 0.5,
                                     resp_late_fraction = 0.5, resp_cor = 0,
                                     n_trials = 10000, start_dose = 1,
                                     n_earlystop = 12, n_elimination = 6,
                                     backfill = c("utility", "equal"),
                                     backfill_extension = 0, n_candidates = 2,
                                     p_saf = NULL, p_tox = NULL,
                                     p_saf_resp = NULL, cutoff_eli = 0.95,
                                     psi00 = 40, psi11 = 60,
                                     psi_resp_no_dlt = 100,
                                     psi_dlt_no_resp = 0,
                                     bfboinet_compatible = FALSE,
                                     keep_trials = FALSE, verbose = FALSE,
                                     seed = 123, paired = FALSE) {

  call_expr <- match.call()
  accrual <- match.arg(accrual)
  event_time <- match.arg(event_time)
  backfill <- match.arg(backfill)
  check_flag(bfboinet_compatible, "bfboinet_compatible")
  check_flag(keep_trials, "keep_trials")
  check_flag(verbose, "verbose")

  bounds <- bf_boin_et_check_design(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, p_saf = p_saf, p_tox = p_tox, p_saf_resp = p_saf_resp,
    psi00 = psi00, psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
    psi_dlt_no_resp = psi_dlt_no_resp
  )
  n_doses <- length(p_true)
  boundary <- check_two_stage_boundary(boundary)
  check_count(n_escalation, "n_escalation", 1L)
  check_count(cohort_size, "cohort_size", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(start_dose, "start_dose", 1L)
  if (start_dose > n_doses) {
    stop("'start_dose' must not exceed the number of doses in 'p_true'",
         call. = FALSE)
  }
  check_count(n_earlystop, "n_earlystop", 1L)
  if (n_earlystop >= boundary$n[1L]) {
    stop("'n_earlystop' must be below the number of patients at the first ",
         "look of 'boundary'", call. = FALSE)
  }
  check_count(n_elimination, "n_elimination", 1L)
  if (!is.numeric(backfill_extension) || length(backfill_extension) != 1L ||
      !is.finite(backfill_extension) || backfill_extension < 0) {
    stop("'backfill_extension' must be a single non-negative number",
         call. = FALSE)
  }
  check_count(n_candidates, "n_candidates", 2L)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(resp_cor, "resp_cor", lower = -1, upper = 1)
  boin_et_check_timing(window, resp_window, accrual_rate, late_fraction,
                       resp_late_fraction)
  par_t <- boin_et_event_params(scenario_rows(p_true), window,
                                late_fraction, event_time,
                                "p_true")
  par_e <- boin_et_event_params(scenario_rows(p_resp), resp_window,
                                resp_late_fraction,
                                event_time, "p_resp")

  # Only the DLT data exclude a dose in this design.
  tox_ok <- boin_et_admissible_table(target, target_resp, cutoff_eli, 0.90,
                                     as.integer(n_earlystop))$tox_ok

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  if (verbose) message("Simulating ", n_trials, " trials ...")

  res <- two_stage_simulate_cpp(
    n_trials = as.integer(n_trials),
    design = list(
      p_true = scenario_rows(p_true), p_resp = scenario_rows(p_resp),
      resp_cor = as.numeric(resp_cor), start_dose = as.integer(start_dose),
      lambda1 = bounds$lambda1, lambda2 = bounds$lambda2, eta1 = bounds$eta1,
      n_elimination = as.integer(n_elimination),
      n_earlystop = as.integer(n_earlystop),
      backfill_extension = as.numeric(backfill_extension),
      tox_ok = as.integer(tox_ok), max_n = as.integer(n_earlystop),
      target = as.numeric(target), psi00 = as.numeric(psi00),
      psi01 = as.numeric(psi_dlt_no_resp),
      psi10 = as.numeric(psi_resp_no_dlt), psi11 = as.numeric(psi11),
      cohort_size = as.integer(cohort_size),
      n_escalation = as.integer(n_escalation),
      equal_backfill = backfill == "equal",
      n_candidates = as.integer(n_candidates),
      looks = boundary$n, fut_resp = boundary$futility_resp,
      fut_tox = boundary$futility_tox, eff_resp = boundary$efficacy_resp,
      eff_tox = boundary$efficacy_tox, compatible = bfboinet_compatible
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

  dose_names <- paste0("DL", seq_len(n_doses))
  matrices <- c("n_stage1", "n_bf", "n_stage2", "n_tox_stage1",
                "n_resp_stage1", "n_tox", "n_resp", "candidate",
                "futility_look", "efficacy_look")
  for (nm in matrices) colnames(res[[nm]]) <- dose_names
  reasons <- two_stage_escalation_reasons()
  outcomes <- c("no_stage2", "futility", "efficacy", "completed")
  stop_reason <- reasons[res$esc_stop + 1L]
  outcome <- outcomes[res$outcome + 1L]
  obd <- res$od
  obd[obd == 0L] <- NA_integer_
  claim <- res$claim == 1L

  percent <- function(x, levels) {
    out <- as.numeric(table(factor(x, levels = levels))) / n_trials * 100
    names(out) <- if (is.numeric(levels)) dose_names else levels
    out
  }
  n_stage1_dose <- colMeans(res$n_stage1)
  n_bf_dose <- colMeans(res$n_bf)
  n_stage2_dose <- colMeans(res$n_stage2)
  n_pts_dose <- n_stage1_dose + n_stage2_dose
  n_tox_dose <- colMeans(res$n_tox)
  n_resp_dose <- colMeans(res$n_resp)

  out <- list(
    design = "Two-stage BF-BOIN-ET",
    target = target,
    target_resp = target_resp,
    p_true = p_true,
    p_resp = p_resp,
    n_doses = n_doses,
    n_trials = n_trials,
    lambda1 = bounds$lambda1,
    lambda2 = bounds$lambda2,
    eta1 = bounds$eta1,
    boundary = boundary,
    sel_percent = percent(obd, seq_len(n_doses)),
    claim_percent = percent(obd[claim], seq_len(n_doses)),
    percent_no_obd = mean(is.na(obd)) * 100,
    candidate_percent = colMeans(res$candidate) * 100,
    n_pts_dose = n_pts_dose,
    n_stage1_dose = n_stage1_dose,
    n_bf_dose = n_bf_dose,
    n_stage2_dose = n_stage2_dose,
    n_tox_dose = n_tox_dose,
    n_resp_dose = n_resp_dose,
    total_n_pts = sum(n_pts_dose),
    total_n_stage1 = sum(n_stage1_dose),
    total_n_bf = sum(n_bf_dose),
    total_n_stage2 = sum(n_stage2_dose),
    total_n_tox = sum(n_tox_dose),
    total_n_resp = sum(n_resp_dose),
    duration = mean(res$duration),
    duration_stage1 = mean(res$duration_stage1),
    duration_stage2 = mean(res$duration - res$duration_stage1),
    stop_reason_percent = percent(stop_reason, reasons),
    outcome_percent = percent(outcome, outcomes),
    settings = list(
      target = target, target_resp = target_resp, p_true = p_true,
      p_resp = p_resp, boundary = boundary, window = window,
      accrual_rate = accrual_rate, n_escalation = n_escalation,
      cohort_size = cohort_size, resp_window = resp_window,
      accrual = accrual, event_time = event_time,
      late_fraction = late_fraction, resp_late_fraction = resp_late_fraction,
      resp_cor = resp_cor, n_trials = n_trials, start_dose = start_dose,
      n_earlystop = n_earlystop, n_elimination = n_elimination,
      backfill = backfill, backfill_extension = backfill_extension,
      n_candidates = n_candidates, p_saf = bounds$p_saf,
      p_tox = bounds$p_tox, p_saf_resp = bounds$p_saf_resp,
      cutoff_eli = cutoff_eli, psi00 = psi00, psi11 = psi11,
      psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp,
      bfboinet_compatible = bfboinet_compatible, seed = seed, paired = paired
    ),
    call = call_expr
  )
  if (keep_trials) {
    mtd_stage1 <- res$mtd_stage1
    mtd_stage1[mtd_stage1 == 0L] <- NA_integer_
    out$trials <- c(
      res[matrices],
      list(stop_reason = stop_reason, outcome = outcome,
           looks_used = res$looks_used, mtd_stage1 = mtd_stage1, obd = obd,
           claim = claim, duration_stage1 = res$duration_stage1,
           duration = res$duration)
    )
  }

  structure(out, class = "two_stage_bf_boin_et_oc")
}
