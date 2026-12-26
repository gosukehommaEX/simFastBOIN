#' Next Dose in a Trial of the Two-Stage Design with Backfill
#'
#' @description
#'   Decide the dose of the next cohort in Stage 1 of a trial run with the
#'   seamless two-stage design with backfill of Takeda et al. (2026), or, while
#'   the last cohort is still under assessment, the dose for a patient who
#'   arrives now, from the entry and event times of the patients so far. Once
#'   the escalation has ended, the function gives the doses of Stage 2. The
#'   rules are those of \code{\link{sim_two_stage_bf_boin_et}}, so the
#'   decisions taken during the trial are the ones whose operating
#'   characteristics it reports.
#'
#' @inheritParams sim_two_stage_bf_boin_et
#' @inheritParams bf_boin_et_next
#'
#' @param backfill
#'   Character string. Rule for the backfill dose: \code{"utility"} for the
#'   open dose with the highest utility or \code{"equal"} for one of the open
#'   doses drawn with equal probability.
#'
#' @param escalation_ended
#'   Logical scalar. \code{TRUE} once the function has ended the escalation, to
#'   choose the doses of Stage 2 from the outcomes of all patients of Stage 1.
#'   Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}. When the escalation ends, \code{decision}
#'   is \code{"stop"} and \code{stop_reason} is \code{"n_escalation"},
#'   \code{"n_earlystop"} or \code{"no_admissible_dose"}; only the last one
#'   ends the trial. With \code{escalation_ended = TRUE}, \code{decision} is
#'   \code{"second stage"} and \code{next_dose} holds the doses of Stage 2, the
#'   highest of them being the estimated MTD.
#'
#' @details
#'   Stage 1 differs from the BF-BOIN-ET design of
#'   \code{\link{bf_boin_et_next}} in three points: only DLT data exclude a
#'   dose, the escalation ends as soon as the dose of the next cohort has
#'   \code{n_earlystop} patients, and every backfilled patient is assigned from
#'   the rates at the time of arrival. A cohort is smaller than
#'   \code{cohort_size} when fewer patients are left before \code{n_earlystop}
#'   is reached at its dose or \code{n_escalation} in the trial; a remark then
#'   tells how many can be treated.
#'
#'   As in \code{\link{sim_two_stage_bf_boin_et}}, one DLT in 3 patients at the
#'   current dose always leads to a stay, even when 1 / 3 is above the
#'   de-escalation boundary that is shown. The backfill doses follow from the
#'   last decision, not from the dose that was given after it: when the last
#'   cohort was treated at a lower dose than the design had called for, they can
#'   include that dose and higher ones.
#'
#'   With \code{backfill = "equal"} the dose of a backfilled patient is drawn
#'   with the random number generator of R when several doses are open: call
#'   \code{\link{set.seed}} first to document an assignment. The function does
#'   not choose the backfill dose for the \code{backfill_extension} of the
#'   simulations, and it does not follow \code{bfboinet_compatible = TRUE}.
#'
#'   In Stage 2 the patients are randomized to the doses given here, and the
#'   boundaries of \code{\link{two_stage_boundary}} decide at every look.
#'
#' @references
#'   Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
#'   two-stage phase I/II trial design with backfill and joint monitoring for
#'   dose optimization. Pharmaceutical Statistics, 25, e70092.
#'   \doi{10.1002/pst.70092}
#'
#' @examples
#' # Three cohorts and two backfilled patients; days since the start of the
#' # trial, windows of 30 days, an escalation of at most nine patients
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2, 1, 3, 3, 3, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2, NA, 3, 3, 3, NA),
#'   enter     = c(0, 10, 20, 50, 60, 70, 80, 101, 110, 120, 125),
#'   tox_time  = c(NA, NA, NA, NA, NA, NA, NA, NA, 118, NA, NA),
#'   resp_time = c(NA, 30, NA, 65, 80, NA, NA, 115, 125, NA, 140)
#' )
#'
#' # Day 124: a patient who arrives now is backfilled
#' two_stage_bf_boin_et_next(target = 0.30, target_resp = 0.25,
#'                           patients = patients, time = 124, n_doses = 5,
#'                           window = 30, n_escalation = 9)
#'
#' # Day 151: the escalation ends, and day 160: the doses of Stage 2
#' two_stage_bf_boin_et_next(target = 0.30, target_resp = 0.25,
#'                           patients = patients, time = 151, n_doses = 5,
#'                           window = 30, n_escalation = 9)$stop_reason
#' two_stage_bf_boin_et_next(target = 0.30, target_resp = 0.25,
#'                           patients = patients, time = 160, n_doses = 5,
#'                           window = 30, n_escalation = 9,
#'                           escalation_ended = TRUE)
#'
#' @seealso \code{\link{sim_two_stage_bf_boin_et}},
#'   \code{\link{two_stage_boundary}}, \code{\link{plot.dose_next}}
#' @export
two_stage_bf_boin_et_next <- function(target, target_resp, patients, time,
                                      n_doses, window, resp_window = window,
                                      n_escalation = 36, cohort_size = 3,
                                      n_earlystop = 12, n_elimination = 6,
                                      backfill = c("utility", "equal"),
                                      n_candidates = 2, p_saf = NULL,
                                      p_tox = NULL, p_saf_resp = NULL,
                                      cutoff_eli = 0.95, psi00 = 40,
                                      psi11 = 60, psi_resp_no_dlt = 100,
                                      psi_dlt_no_resp = 0,
                                      escalation_ended = FALSE) {

  backfill <- match.arg(backfill)
  check_flag(escalation_ended, "escalation_ended")
  bounds <- bf_boin_et_check_design(
    target = target, target_resp = target_resp, p_true = NULL, p_resp = NULL,
    p_saf = p_saf, p_tox = p_tox, p_saf_resp = p_saf_resp, psi00 = psi00,
    psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
    psi_dlt_no_resp = psi_dlt_no_resp
  )
  check_count(n_doses, "n_doses", 1L)
  check_count(n_escalation, "n_escalation", 1L)
  check_count(cohort_size, "cohort_size", 1L)
  check_count(n_earlystop, "n_earlystop", 1L)
  check_count(n_elimination, "n_elimination", 1L)
  check_count(n_candidates, "n_candidates", 2L)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses,
                            backfill = TRUE)
  max_n <- length(pts$dose)
  # Only the DLT data exclude a dose in this design.
  tox_ok <- boin_et_admissible_table(target, target_resp, cutoff_eli, 0.90,
                                     max_n)$tox_ok

  res <- two_stage_next_cpp(
    list(
      lambda1 = bounds$lambda1, lambda2 = bounds$lambda2, eta1 = bounds$eta1,
      n_elimination = as.integer(n_elimination),
      n_earlystop = as.integer(n_earlystop), tox_ok = as.integer(tox_ok),
      max_n = as.integer(max_n), target = as.numeric(target),
      psi00 = as.numeric(psi00), psi01 = as.numeric(psi_dlt_no_resp),
      psi10 = as.numeric(psi_resp_no_dlt), psi11 = as.numeric(psi11),
      n_escalation = as.integer(n_escalation),
      equal_backfill = backfill == "equal",
      n_candidates = as.integer(n_candidates),
      window = as.numeric(window), resp_window = as.numeric(resp_window)
    ),
    pts, as.numeric(time), as.integer(n_doses), escalation_ended
  )

  last <- max(pts$cohort)
  current <- pts$dose[match(last, pts$cohort)] + 1L
  here <- dose_next_label(current)
  rate <- res$pt[current]
  one_in_three <- res$n[current] == 3L && res$y[current] == 1L
  category <- if (rate <= bounds$lambda1) {
    1L
  } else if (rate > bounds$lambda2 && !one_in_three) {
    -1L
  } else {
    0L
  }
  compared <- if (one_in_three) {
    paste("One of the three patients at", here, "had a DLT")
  } else {
    next_dose_interval_rule(rate, category, bounds$lambda1, bounds$lambda2,
                            c("lambda1", "lambda2"), here)
  }

  open_doses <- NULL
  if (!escalation_ended && (res$waiting || res$window_open)) {
    open <- res$open + 1L
    open_doses <- list(
      dose = if (res$backfill >= 0L) res$backfill + 1L else NA_integer_,
      values = if (length(open) > 0L) {
        data.frame(dose = open, value = res$value)
      },
      reason = if (res$backfill < 0L) {
        paste("No dose below the current one had a response rate of at least",
              "eta1 and was admissible at the last decision, or every such",
              "dose has the number of patients of 'n_earlystop'.")
      } else if (length(open) == 1L) {
        paste0("Dose ", open, " is the only dose open for backfilling.")
      } else {
        paste0("Of ", dose_next_series(open), ", which are open for ",
               "backfilling, dose ", res$backfill + 1L,
               if (backfill == "equal") {
                 " was drawn with equal probabilities."
               } else {
                 " has the highest utility."
               })
      }
    )
    if (res$backfill + 1L >= current) {
      open_doses$reason <- paste(
        open_doses$reason, "It is not below the current dose, because the",
        "doses open for backfilling come from the last decision, which had",
        "called for another dose than the one of the last cohort."
      )
    }
  }

  chosen <- which(res$candidate == 1L)
  note <- NA_character_
  if (escalation_ended) {
    n_open <- sum(pts$end_tox > time | pts$end_resp > time)
    reason <- if (res$waiting) {
      paste("The doses of the second stage are chosen once every patient has",
            "finished both assessments;", n_open,
            if (n_open == 1L) "has not." else "have not.")
    } else if (res$stop) {
      "The DLT data of the first stage exclude the lowest dose."
    } else if (length(chosen) == 1L) {
      paste0("Dose ", res$mtd, " is the estimated MTD, and no lower dose has ",
             "patients.")
    } else {
      paste0("Dose ", res$mtd, " is the estimated MTD, and ",
             if (length(chosen) == 2L) "dose " else "",
             if (length(chosen) == 2L) {
               chosen[1L]
             } else {
               dose_next_series(chosen[-length(chosen)])
             },
             if (length(chosen) == 2L) " has" else " have",
             " the highest utility among the lower doses.")
    }
  } else if (res$waiting) {
    reason <- next_dose_dlt_pending(pts, time, here)
    note <- dose_next_pending_exclusion(res$excluded, tox_ok, res$n, res$y,
                                        n_elimination)
  } else {
    reason <- paste0(compared, ": the rule calls for ",
                     c("a de-escalation", "a stay",
                       "an escalation")[category + 2L], ".")
    stop_word <- if (res$stop) {
      two_stage_escalation_reasons()[res$stop_code + 1L]
    } else {
      ""
    }
    places <- min(n_earlystop - res$n[max(res$`next`, 1L)],
                  n_escalation - res$n_esc)
    if (stop_word == "n_escalation") {
      reason <- paste0(reason, " The escalation ends after ", res$n_esc,
                       " patients in its cohorts, the number of ",
                       "'n_escalation'.")
    } else if (stop_word == "n_earlystop") {
      reason <- paste0(reason, " The escalation ends, because dose ",
                       res$`next`, ", the next one, has ",
                       res$n[res$`next`], " patients, the number of ",
                       "'n_earlystop'.")
    } else if (!res$stop) {
      note <- dose_next_move_note(current + category, res$`next`, current,
                                  res$excluded)
      if (places < cohort_size) {
        note <- c(note, paste0(
          "The next cohort takes at most ", places,
          if (places == 1L) " patient" else " patients",
          ", the number left before 'n_earlystop' or 'n_escalation' is ",
          "reached."
        ))
      }
    }
    if (res$window_open) {
      note <- c(note, paste0(
        "In the simulations the next step follows when the DLT window of the ",
        "last patient of the cohort ends, at ", format(res$window_end),
        ", and the patients who arrive before then are backfilled."
      ))
    }
    if (res$stop && stop_word != "no_admissible_dose") {
      note <- c(note, paste(
        "Call the function with 'escalation_ended = TRUE' for the doses of",
        "the second stage."
      ))
    }
  }

  note <- c(note, dose_next_exclusions(
    which(res$excluded), integer(0), res$n, res$y, res$x,
    tabulate(pts$dose[pts$end_tox > time] + 1L, n_doses)
  ))

  tried <- res$n > 0L
  doses <- data.frame(
    n_pts = res$n,
    n_pending = next_dose_pending(pts, time, n_doses),
    n_tox = res$y,
    n_resp = res$x,
    tox_rate = ifelse(tried, res$pt, NA_real_),
    resp_rate = ifelse(tried, res$pe, NA_real_)
  )
  if (!is.null(open_doses$values)) {
    doses$value <- NA_real_
    doses$value[open_doses$values$dose] <- open_doses$values$value
  }
  doses$excluded <- res$excluded

  dose_next_object(
    design = "Two-stage BF-BOIN-ET",
    rules = c(
      "target DLT rate" = format(target),
      "DLT rate" = paste0("escalate at most ",
                          dose_next_number(bounds$lambda1),
                          ", de-escalate above ",
                          dose_next_number(bounds$lambda2)),
      "response rate" = paste("backfill from the lowest dose with at least",
                              dose_next_number(bounds$eta1))
    ),
    current = current,
    next_dose = if (escalation_ended) {
      chosen
    } else if (res$waiting || res$stop) {
      integer(0)
    } else {
      res$`next`
    },
    doses = doses,
    reason = reason,
    note = c(note, pts$note),
    waiting = res$waiting,
    stop_reason = if (res$stop) {
      two_stage_escalation_reasons()[res$stop_code + 1L]
    } else {
      NA_character_
    },
    backfill = open_doses,
    second_stage = escalation_ended && !res$stop,
    settings = list(
      target = target, target_resp = target_resp, time = time,
      n_doses = n_doses, window = window, resp_window = resp_window,
      n_escalation = n_escalation, cohort_size = cohort_size,
      n_earlystop = n_earlystop, n_elimination = n_elimination,
      backfill = backfill, n_candidates = n_candidates,
      p_saf = bounds$p_saf, p_tox = bounds$p_tox,
      p_saf_resp = bounds$p_saf_resp, cutoff_eli = cutoff_eli,
      psi00 = psi00, psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
      psi_dlt_no_resp = psi_dlt_no_resp,
      escalation_ended = escalation_ended, lambda1 = bounds$lambda1,
      lambda2 = bounds$lambda2, eta1 = bounds$eta1
    )
  )
}
