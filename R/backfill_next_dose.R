#' Next Dose of the BOIN Designs with Backfilling
#'
#' @description
#'   Internal function behind \code{\link{bf_boin_next}} and
#'   \code{\link{be_boin_next}}, whose arguments it takes.
#'
#' @param design
#'   Character scalar. \code{"bf_boin"} or \code{"be_boin"}.
#'
#' @return
#'   An object of class \code{dose_next}.
#'
#' @keywords internal
#' @noRd
backfill_next_dose <- function(design, target, patients, time, n_doses,
                               window, resp_window, n_cap, backfill_dose,
                               conflict_dose, n_earlystop, p_saf, p_tox,
                               cutoff_eli, extrasafe, offset,
                               n_earlystop_rule, stay_on_1_of_3 = FALSE,
                               max_pending_ratio = NULL, min_completed = NULL,
                               min_follow_up = 0) {

  imputation <- design == "be_boin"
  rules <- if (imputation) {
    tite_rules("imputation", max_pending_ratio, min_completed, min_follow_up)
  } else {
    list(max_pending_ratio = 1, min_completed = 0L, min_follow_up = 0)
  }
  check_count(n_doses, "n_doses", 1L)
  check_count(n_cap, "n_cap", 1L)
  check_count(n_earlystop, "n_earlystop", 1L)
  check_flag(extrasafe, "extrasafe")
  check_flag(stay_on_1_of_3, "stay_on_1_of_3")
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses,
                            backfill = TRUE)
  bound <- boin_boundary(target, max(length(pts$dose), 3L), p_saf = p_saf,
                         p_tox = p_tox, cutoff_eli = cutoff_eli,
                         extrasafe = extrasafe, offset = offset,
                         stay_on_1_of_3 = stay_on_1_of_3)
  b_elim <- bound$b_elim
  b_elim[is.na(b_elim)] <- 0L

  res <- backfill_next_cpp(
    c(list(
      imputation = imputation, n_earlystop = as.integer(n_earlystop),
      early_stop_simple = n_earlystop_rule == "simple",
      extrasafe = extrasafe, target = as.numeric(target),
      cutoff_eli = as.numeric(cutoff_eli), offset = as.numeric(offset),
      b_esc = bound$b_esc, b_deesc = bound$b_deesc,
      b_elim = as.integer(b_elim), lambda_e = bound$lambda_e,
      lambda_d = bound$lambda_d, window = as.numeric(window),
      n_cap = as.integer(n_cap),
      backfill_dose = match(backfill_dose, c("highest", "lowest")) - 1L,
      conflict_dose = match(conflict_dose, c("highest", "lowest")) - 1L
    ), rules),
    pts, as.numeric(time), as.integer(n_doses)
  )

  current <- pts$dose[match(max(pts$cohort), pts$cohort)] + 1L
  here <- dose_next_label(current)
  rate <- res$rate[current]
  # The lowest dose eliminated closes every higher one as well.
  lowest_out <- match(TRUE, res$eliminated)
  out_text <- if (!is.na(lowest_out)) {
    n_out <- if (imputation) res$n[lowest_out] else res$n_done[lowest_out]
    paste0("Dose ", lowest_out, " is eliminated (", res$y[lowest_out], " DLT",
           if (res$y[lowest_out] != 1L) "s", " in ", n_out, " patients)",
           if (lowest_out < n_doses) ", and every higher dose with it", ".")
  }
  note <- NA_character_
  backfill <- NULL
  words <- c("an escalation", "a stay", "a de-escalation")

  if (res$waiting) {
    reason <- if (!imputation) {
      next_dose_dlt_pending(pts, time, here)
    } else {
      paste0(res$pending[current], " of the ", res$n[current], " patients at ",
             here, if (res$pending[current] == 1L) " is" else " are",
             " still under assessment, and the rules of ",
             "'max_pending_ratio', 'min_completed' and 'min_follow_up' ask ",
             "for more follow-up before the next cohort.")
    }
    backfill <- list(
      dose = if (res$backfill >= 0L) res$backfill + 1L else NA_integer_,
      values = NULL,
      reason = if (res$backfill >= 0L) {
        paste0("Dose ", res$backfill + 1L, " is the ", backfill_dose,
               " dose below the current one that is open: a response has been ",
               "observed at it or at a lower dose, it has fewer patients than ",
               "'n_cap' and its data do not close it.")
      } else if (current == 1L) {
        "The current dose is the lowest, so there is no dose to backfill."
      } else {
        paste("No dose below the current one has a response at it or at a",
              "lower dose, fewer patients than 'n_cap' and data that do not",
              "close it.")
      }
    )
    if (!is.null(out_text)) note <- out_text
  } else if (res$eliminated[current]) {
    reason <- out_text
    if (!res$stop && res$`next` < lowest_out - 1L) {
      note <- paste0("The data pooled with the backfilled doses lead to dose ",
                     res$`next`, ".")
    }
  } else {
    # With pending patients the design de-escalates only when the DLTs observed
    # reach the target among all patients at the dose.
    held <- imputation && res$pending[current] > 0L &&
      rate > bound$lambda_d &&
      res$y[current] / res$n[current] < target - 1e-12
    own <- if (held) {
      1L
    } else if (res$pending[current] == 0L || !imputation) {
      n <- res$n_done[current]
      if (res$y[current] <= bound$b_esc[n]) {
        0L
      } else if (res$y[current] >= bound$b_deesc[n]) {
        2L
      } else {
        1L
      }
    } else if (rate <= bound$lambda_e) {
      0L
    } else if (rate > bound$lambda_d) {
      2L
    } else {
      1L
    }
    reason <- paste0(
      next_dose_interval_rule(rate, if (held) -1L else 1L - own,
                              bound$lambda_e, bound$lambda_d,
                              c("lambda_e", "lambda_d"), here),
      if (held) {
        paste0(", but the DLTs observed, ", res$y[current], " in ",
               res$n[current], " patients, are below the target rate")
      },
      ": the rule calls for ", words[own + 1L], "."
    )
    if (stay_on_1_of_3 && res$n_done[current] == 3L &&
        res$y[current] == 1L) {
      reason <- paste0("One of the three patients at ", here, " had a DLT: ",
                       "the rule calls for a stay.")
    }
    if (!res$stop) {
      note <- if (res$decision != own) {
        paste0("The data of a backfilled dose disagree with that decision, ",
               "and the pooled data call for ", words[res$decision + 1L], ".")
      } else if (res$decision == 2L && res$`next` < current - 1L) {
        paste0("The data pooled with the backfilled doses lead to dose ",
               res$`next`, ".")
      } else {
        dose_next_move_note(current + 1L - res$decision, res$`next`, current,
                            res$eliminated)
      }
      if (res$decision != own) {
        note <- c(note, dose_next_move_note(
          if (res$decision == 2L) res$`next` else current + 1L - res$decision,
          res$`next`, current, res$eliminated
        ))
      }
    }
    if (!is.null(out_text)) note <- c(note, out_text)
  }

  doses <- data.frame(
    n_pts = res$n,
    n_pending = res$pending,
    n_tox = res$y,
    n_resp = as.integer(tabulate(pts$dose[pts$resp == 1L] + 1L, n_doses)),
    tox_rate = res$rate,
    excluded = res$eliminated
  )
  dose_next_object(
    design = if (imputation) "BE-BOIN" else "BF-BOIN",
    rules = c(
      "target DLT rate" = format(target),
      "DLT rate" = paste0("escalate at most ",
                          dose_next_number(bound$lambda_e),
                          ", de-escalate above ",
                          dose_next_number(bound$lambda_d))
    ),
    current = current,
    next_dose = if (res$waiting || res$stop) integer(0) else res$`next`,
    doses = doses,
    reason = reason,
    note = c(note, pts$note),
    waiting = res$waiting,
    stop_reason = if (res$stop) {
      c("lowest_dose_eliminated", "lowest_dose_too_toxic",
        "n_earlystop")[res$stop_code + 1L]
    } else {
      NA_character_
    },
    backfill = backfill,
    settings = c(
      list(target = target, time = time, n_doses = n_doses, window = window,
           resp_window = resp_window, n_cap = n_cap,
           backfill_dose = backfill_dose, conflict_dose = conflict_dose),
      if (imputation) rules else list(stay_on_1_of_3 = stay_on_1_of_3),
      list(n_earlystop = n_earlystop, n_earlystop_rule = n_earlystop_rule,
           p_saf = bound$p_saf, p_tox = bound$p_tox, cutoff_eli = cutoff_eli,
           extrasafe = extrasafe, offset = offset, lambda_e = bound$lambda_e,
           lambda_d = bound$lambda_d)
    )
  )
}
