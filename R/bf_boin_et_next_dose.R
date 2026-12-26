#' Next Dose of the Designs on the Engine of BF-BOIN-ET
#'
#' @description
#'   Internal function behind \code{\link{bf_boin_et_next}} and
#'   \code{\link{mab_boin_next}}, whose arguments it takes.
#'
#' @param algorithm
#'   Character scalar. Algorithm of MAB-BOIN, or \code{NA} for BF-BOIN-ET.
#'
#' @return
#'   An object of class \code{dose_next}.
#'
#' @keywords internal
#' @noRd
bf_boin_et_next_dose <- function(target, target_resp, patients, time, n_doses,
                                 window, resp_window, n_earlystop,
                                 n_elimination, suspend, p_saf, p_tox,
                                 p_saf_resp, cutoff_eli, cutoff_eli_resp,
                                 psi00, psi11, psi_resp_no_dlt,
                                 psi_dlt_no_resp, algorithm = NA_character_,
                                 safe_range = "below",
                                 require_response = FALSE) {

  bandit <- !is.na(algorithm)
  bounds <- bf_boin_et_check_design(
    target = target, target_resp = target_resp, p_true = NULL, p_resp = NULL,
    p_saf = p_saf, p_tox = p_tox, p_saf_resp = p_saf_resp, psi00 = psi00,
    psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
    psi_dlt_no_resp = psi_dlt_no_resp
  )
  check_count(n_doses, "n_doses", 1L)
  check_count(n_earlystop, "n_earlystop", 1L)
  check_count(n_elimination, "n_elimination", 1L)
  if (!is.numeric(suspend) || length(suspend) != 1L || !is.finite(suspend) ||
      suspend < 0 || suspend > 1) {
    stop("'suspend' must be a single number from 0 to 1", call. = FALSE)
  }
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  pts <- next_dose_patients(patients, time, window, resp_window, n_doses,
                            backfill = TRUE)
  max_n <- length(pts$dose)
  adm <- boin_et_admissible_table(target, target_resp, cutoff_eli,
                                  cutoff_eli_resp, max_n)

  res <- bf_boin_et_next_cpp(
    list(
      lambda1 = bounds$lambda1, lambda2 = bounds$lambda2, eta1 = bounds$eta1,
      n_elimination = as.integer(n_elimination),
      n_earlystop = as.integer(n_earlystop), suspend = as.numeric(suspend),
      tox_ok = as.integer(adm$tox_ok), resp_ok = as.integer(adm$resp_ok),
      max_n = as.integer(max_n), target = as.numeric(target),
      psi00 = as.numeric(psi00), psi01 = as.numeric(psi_dlt_no_resp),
      psi10 = as.numeric(psi_resp_no_dlt), psi11 = as.numeric(psi11),
      bandit = if (bandit) {
        match(algorithm, mab_boin_algorithms()) - 1L
      } else {
        -1L
      },
      interim_range = safe_range == "interim",
      require_response = require_response,
      window = as.numeric(window), resp_window = as.numeric(resp_window)
    ),
    pts, as.numeric(time), as.integer(n_doses)
  )

  last <- max(pts$cohort)
  current <- pts$dose[match(last, pts$cohort)] + 1L
  here <- dose_next_label(current)
  tried <- res$n > 0L
  excluded <- res$excluded_tox | res$excluded_resp
  rate <- res$pt[current]
  one_in_three <- !bandit && res$n[current] == 3L && res$y[current] == 1L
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

  backfill <- NULL
  note <- NA_character_
  if (res$waiting || res$window_open) {
    open <- res$open + 1L
    values <- if (length(open) > 0L) {
      data.frame(dose = open, value = res$value)
    }
    backfill <- list(
      dose = if (res$backfill >= 0L) res$backfill + 1L else NA_integer_,
      values = values,
      reason = if (bandit) {
        mab_boin_backfill_reason(res, algorithm, safe_range, compared, values)
      } else if (res$backfill < 0L) {
        paste("No dose below the current one had a response rate of at least",
              "eta1 and was admissible at the last decision, or every such",
              "dose has the number of patients of 'n_earlystop'.")
      } else if (length(open) == 1L) {
        paste0("Dose ", open, " is the only dose open for backfilling.")
      } else {
        paste0("Of ", dose_next_series(open), ", which are open for ",
               "backfilling, dose ", res$backfill + 1L,
               " has the highest utility.")
      }
    )
    if (!bandit && length(open) > 1L && pts$cohort[length(pts$cohort)] > 0L) {
      backfill$reason <- paste(
        backfill$reason, "The first patient backfilled after a cohort is",
        "assigned from the rates at the last decision, so that these",
        "utilities do not use the events observed since then."
      )
    }
    if (!bandit && res$backfill + 1L >= current) {
      backfill$reason <- paste(
        backfill$reason, "It is not below the current dose, because the",
        "doses open for backfilling come from the last decision, which had",
        "called for another dose than the one of the last cohort."
      )
    }
  }
  if (res$waiting) {
    reason <- next_dose_dlt_pending(pts, time, here)
    note <- dose_next_pending_exclusion(
      excluded, adm$tox_ok, res$n, res$y, n_elimination
    )
  } else {
    reason <- paste0(compared, ": the rule calls for ",
                     c("a de-escalation", "a stay",
                       "an escalation")[category + 2L], ".")
    if (!res$stop) {
      note <- dose_next_move_note(current + category, res$`next`, current,
                                  excluded)
    }
    if (res$window_open) {
      note <- c(note, paste0(
        "In the simulations the next cohort starts when the DLT window of the ",
        "last patient of the cohort ends, at ", format(res$window_end),
        ", and the patients who arrive before then are backfilled."
      ))
    }
  }

  note <- c(note, dose_next_exclusions(
    which(res$excluded_tox), which(res$excluded_resp), res$n, res$y,
    res$x, tabulate(pts$dose[pts$end_tox > time] + 1L, n_doses),
    tabulate(pts$dose[pts$end_resp > time] + 1L, n_doses)
  ))

  doses <- data.frame(
    n_pts = res$n,
    n_pending = next_dose_pending(pts, time, n_doses),
    n_tox = res$y,
    n_resp = res$x,
    tox_rate = ifelse(tried, res$pt, NA_real_),
    resp_rate = ifelse(tried, res$pe, NA_real_)
  )
  if (!is.null(backfill$values)) {
    doses$value <- NA_real_
    doses$value[backfill$values$dose] <- backfill$values$value
  }
  doses$excluded <- excluded

  rules <- c(
    "target DLT rate" = format(target),
    "DLT rate" = paste0("escalate at most ", dose_next_number(bounds$lambda1),
                        ", de-escalate above ",
                        dose_next_number(bounds$lambda2))
  )
  if (bandit) {
    rules <- c(rules, algorithm = gsub("_", "-", algorithm))
  } else {
    rules <- c(rules, "response rate" = paste("backfill from the lowest dose",
                                              "with at least",
                                              dose_next_number(bounds$eta1)))
  }
  dose_next_object(
    design = if (bandit) "MAB-BOIN" else "BF-BOIN-ET",
    rules = rules,
    current = current,
    next_dose = if (res$waiting || res$stop) integer(0) else res$`next`,
    doses = doses,
    reason = reason,
    note = c(note, pts$note),
    waiting = res$waiting,
    stop_reason = if (res$stop) {
      bf_boin_et_stop_reasons()[res$stop_code + 1L]
    } else {
      NA_character_
    },
    backfill = backfill,
    settings = c(
      list(target = target, target_resp = target_resp, time = time,
           n_doses = n_doses, window = window, resp_window = resp_window),
      if (bandit) {
        list(algorithm = algorithm, safe_range = safe_range,
             require_response = require_response)
      } else {
        list(suspend = suspend, p_saf_resp = bounds$p_saf_resp, psi00 = psi00,
             psi11 = psi11, psi_resp_no_dlt = psi_resp_no_dlt,
             psi_dlt_no_resp = psi_dlt_no_resp)
      },
      list(n_earlystop = n_earlystop, n_elimination = n_elimination,
           p_saf = bounds$p_saf, p_tox = bounds$p_tox,
           cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
           lambda1 = bounds$lambda1, lambda2 = bounds$lambda2,
           eta1 = if (bandit) NULL else bounds$eta1)
    )
  )
}
