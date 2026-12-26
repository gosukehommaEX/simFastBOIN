#' Next Dose of the Designs of the BOIN-ET Family with Rates
#'
#' @description
#'   Internal function behind \code{\link{tite_boin_et_next}},
#'   \code{\link{gboin_et_next}} and \code{\link{tite_gboin_et_next}}.
#'
#' @param design
#'   Character scalar. Name of the design.
#'
#' @param patients
#'   List as returned by \code{next_dose_patients()}, with the categories of
#'   the outcomes, 0 without an event, in \code{dlt} and \code{resp}.
#'
#' @param current
#'   Integer scalar. Dose of the last cohort.
#'
#' @param boundary
#'   Object returned by \code{\link{boin_et_boundary}}.
#'
#' @param eli
#'   List with the limits \code{p_eli} and \code{p_eli_resp} of the exclusion
#'   rules.
#'
#' @param settings
#'   List of further settings kept in the result.
#'
#' @return
#'   An object of class \code{dose_next}.
#'
#' @keywords internal
#' @noRd
gboin_et_next_dose <- function(design, patients, time, n_doses, current,
                               score, score_resp, window, resp_window,
                               min_completed_share, n_earlystop, boundary, eli,
                               cutoff_eli, cutoff_eli_resp, boinet_compatible,
                               settings = list()) {

  check_flag(boinet_compatible, "boinet_compatible")
  if (boinet_compatible) boundary <- boin_et_grid_boundary(boundary)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  if (!is.null(n_earlystop)) check_count(n_earlystop, "n_earlystop", 1L)
  if (!is.numeric(min_completed_share) || length(min_completed_share) != 1L ||
      !is.finite(min_completed_share) || min_completed_share < 0 ||
      min_completed_share > 1) {
    stop("'min_completed_share' must be a single number from 0 to 1",
         call. = FALSE)
  }
  res <- gboin_et_next_cpp(
    list(
      score = as.numeric(score), score_resp = as.numeric(score_resp),
      n_earlystop = if (is.null(n_earlystop)) {
        .Machine$integer.max
      } else {
        as.integer(n_earlystop)
      },
      lambda1 = boundary$lambda1, lambda2 = boundary$lambda2,
      eta1 = boundary$eta1, p_eli = as.numeric(eli$p_eli),
      p_eli_resp = as.numeric(eli$p_eli_resp),
      cutoff_eli = as.numeric(cutoff_eli),
      cutoff_eli_resp = as.numeric(cutoff_eli_resp),
      boinet_compatible = boinet_compatible,
      min_completed_share = as.numeric(min_completed_share),
      window = as.numeric(window), resp_window = as.numeric(resp_window)
    ),
    patients, as.numeric(time), as.integer(n_doses), as.integer(current)
  )

  graded <- grepl("gBOIN", design)
  here <- dose_next_label(current)
  stopped <- !res$waiting && all(is.na(res$`next`))
  next_dose <- unique(res$`next`[!is.na(res$`next`)])
  rule <- unique(res$rule)
  pt <- res$pt[current]
  pe <- res$pe[current]
  lambda1 <- boundary$lambda1
  lambda2 <- boundary$lambda2
  eta1 <- boundary$eta1
  note <- NA_character_
  if (res$waiting) {
    reason <- next_dose_waiting(res$done, res$n[current], min_completed_share,
                                here)
  } else {
    category <- if (pt <= lambda1) 1L else if (pt >= lambda2) -1L else 0L
    text <- paste0(
      next_dose_interval_rule(pt, category, lambda1, lambda2,
                              c("lambda1", "lambda2"), here,
                              open_upper = FALSE),
      ", and the response rate is ", dose_next_number(pe), ", ",
      if (pe <= eta1) "at most" else "above", " eta1 = ",
      dose_next_number(eta1), ": "
    )
    if (graded) {
      text <- sub("The DLT rate", "The mean toxicity score", text)
      text <- sub("the response rate", "the mean efficacy score", text)
    }
    what <- if (category > 0L && pe <= eta1) {
      "the rule calls for an escalation."
    } else if (category < 0L) {
      "the rule calls for a de-escalation."
    } else if (pe > eta1) {
      "the rule calls for a stay."
    } else if (current < n_doses && res$n[current + 1L] == 0L) {
      "the rule calls for the next higher dose, which has not been tried."
    } else {
      near <- intersect((current - 1L):(current + 1L), seq_len(n_doses))
      paste0("the rule calls for the dose with the highest ",
             if (graded) "mean efficacy score" else "response rate",
             " among doses ", paste(near, collapse = ", "), ".")
    }
    reason <- paste0(text, what)
    if (!stopped && length(rule) == 1L) {
      note <- dose_next_move_note(rule, next_dose[1L], current,
                                  !res$admissible)
    }
  }
  note <- c(note, dose_next_exclusions(
    which(!res$tox_ok), which(!res$resp_ok), res$n,
    if (graded) res$pt else res$rt, if (graded) res$pe else res$re,
    graded = graded, upward = !boinet_compatible
  ))

  tried <- res$n > 0L
  doses <- data.frame(n_pts = res$n)
  if (!is.null(settings$window)) {
    doses$n_pending <- next_dose_pending(patients, time, n_doses)
  }
  if (graded) {
    doses$tox_score <- res$rt
    doses$resp_score <- res$re
  } else {
    doses$n_tox <- as.integer(res$rt)
    doses$n_resp <- as.integer(res$re)
  }
  estimates <- if (graded) c("tox_mean", "resp_mean") else
    c("tox_rate", "resp_rate")
  doses[[estimates[1L]]] <- ifelse(tried, res$pt, NA_real_)
  doses[[estimates[2L]]] <- ifelse(tried, res$pe, NA_real_)
  if (!is.null(settings$window)) {
    doses$ess_tox <- next_dose_effective_n(patients, patients$end_tox, time,
                                           window, n_doses)
    doses$ess_resp <- next_dose_effective_n(patients, patients$end_resp, time,
                                            resp_window, n_doses)
  }
  doses$excluded <- !res$admissible
  what <- if (graded) c("toxicity score", "efficacy score") else
    c("DLT rate", "response rate")
  dose_next_object(
    design = design,
    rules = stats::setNames(
      c(format(round(boundary$target, 4)),
        format(round(boundary$target_resp, 4)),
        paste0("low at most ", dose_next_number(lambda1), ", high at least ",
               dose_next_number(lambda2)),
        paste("above", dose_next_number(eta1), "for a stay")),
      c(paste("target", what[1L]), paste("target", what[2L]), what)
    ),
    current = current,
    next_dose = next_dose,
    doses = doses,
    reason = reason,
    note = c(note, patients$note),
    waiting = res$waiting,
    stop_reason = if (stopped) {
      boin_et_stop_reasons()[res$stop_code + 1L]
    } else {
      NA_character_
    },
    settings = c(
      list(target = boundary$target, target_resp = boundary$target_resp),
      settings,
      list(n_earlystop = n_earlystop, p_saf = boundary$p_saf,
           p_tox = boundary$p_tox, p_saf_resp = boundary$p_saf_resp,
           cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
           p_eli = eli$p_eli, p_eli_resp = eli$p_eli_resp,
           boinet_compatible = boinet_compatible, lambda1 = lambda1,
           lambda2 = lambda2, eta1 = eta1)
    )
  )
}
