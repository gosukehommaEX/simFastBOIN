#' Next Dose of the Designs of the BOIN12 Family
#'
#' @description
#'   Internal function behind \code{\link{tite_boin12_next}},
#'   \code{\link{pkboin12_next}}, \code{\link{tite_pkboin12_next}},
#'   \code{\link{comb_boin12_next}} and \code{\link{tite_comb_boin12_next}}.
#'
#' @param design
#'   Character scalar. Name of the design.
#'
#' @param patients
#'   List as returned by \code{next_dose_patients()}, with the column
#'   \code{pk} for the designs with PK values.
#'
#' @param dims
#'   Integer vector. Number of doses, or the numbers of levels of two drugs.
#'
#' @param current
#'   Integer scalar. Index of the dose of the last cohort.
#'
#' @param pk
#'   \code{NULL}, or a list with \code{pk_target}, \code{pk_low},
#'   \code{cutoff_eli_pk} and \code{n_eli_pk}.
#'
#' @param rules
#'   List of the arguments of the design: \code{pending_estimate},
#'   \code{pending_use}, \code{min_completed_share}, \code{n_earlystop},
#'   \code{n_earlystop_rule}, \code{p_saf}, \code{p_tox}, \code{cutoff_eli},
#'   \code{cutoff_eli_resp}, \code{extrasafe}, \code{offset}, \code{psi00},
#'   \code{psi11}, \code{benchmark_weight}, \code{utility_prior},
#'   \code{n_star}, \code{n_explore}, \code{tie_break}, \code{no_candidate} and
#'   \code{explore_from}.
#'
#' @param settings
#'   List of further settings kept in the result.
#'
#' @return
#'   An object of class \code{dose_next}.
#'
#' @keywords internal
#' @noRd
boin12_next_dose <- function(design, target, target_resp, patients, time,
                             dims, current, window, resp_window, rules,
                             pk = NULL, settings = list()) {

  comb <- length(dims) == 2L
  n_doses <- prod(dims)
  check_count(rules$n_star, "n_star", 1L)
  if (!comb) check_count(rules$n_explore, "n_explore", 1L)
  if (!is.null(rules$n_earlystop)) {
    check_count(rules$n_earlystop, "n_earlystop", 1L)
  }
  check_scalar_prob(rules$cutoff_eli, "cutoff_eli")
  check_scalar_prob(rules$cutoff_eli_resp, "cutoff_eli_resp")
  share <- rules$min_completed_share
  if (!is.numeric(share) || length(share) != 1L || !is.finite(share) ||
      share < 0 || share > 1) {
    stop("'min_completed_share' must be a single number from 0 to 1",
         call. = FALSE)
  }
  des <- boin12_check_design(
    target, target_resp, p_saf = rules$p_saf, p_tox = rules$p_tox,
    psi00 = rules$psi00, psi11 = rules$psi11,
    benchmark_weight = rules$benchmark_weight,
    utility_prior = rules$utility_prior
  )
  input <- list(
    n_earlystop = if (is.null(rules$n_earlystop)) {
      0L
    } else {
      as.integer(rules$n_earlystop)
    },
    early_stop_simple = as.integer(rules$n_earlystop_rule == "simple"),
    n_star = as.integer(rules$n_star),
    n_explore = if (comb) 0L else as.integer(rules$n_explore),
    tie_random = as.integer(rules$tie_break == "random"),
    stop_no_candidate = as.integer(rules$no_candidate == "stop"),
    explore_admissible_only = as.integer(rules$explore_from == "admissible"),
    lambda_e = des$lambda_e, lambda_d = des$lambda_d,
    psi00 = as.numeric(rules$psi00), psi11 = as.numeric(rules$psi11),
    alpha = as.numeric(des$utility_prior[1L]),
    beta = as.numeric(des$utility_prior[2L]),
    u_benchmark = des$u_benchmark / 100,
    target = as.numeric(target), target_resp = as.numeric(target_resp),
    cutoff_eli = as.numeric(rules$cutoff_eli),
    cutoff_eli_resp = as.numeric(rules$cutoff_eli_resp),
    pending = as.integer(rules$pending_estimate == "marginal"),
    min_completed_share = as.numeric(share),
    window = as.numeric(window), resp_window = as.numeric(resp_window)
  )
  pk_cut <- NULL
  if (comb) {
    check_flag(rules$extrasafe, "extrasafe")
    check_comb_offset(rules$offset, rules$cutoff_eli)
    input$cutoff_lowest <- as.numeric(rules$cutoff_eli) -
      if (rules$extrasafe) rules$offset else 0
    input$pending_use <- as.integer(rules$pending_use == "utility")
    res <- comb_boin12_next_cpp(input, patients, as.numeric(time),
                                as.integer(dims[1L]), as.integer(dims[2L]),
                                as.integer(current) - 1L)
  } else {
    pk_part <- list()
    if (!is.null(pk)) {
      check_count(pk$n_eli_pk, "n_eli_pk", 2L)
      check_scalar_prob(pk$cutoff_eli_pk, "cutoff_eli_pk")
      pk$pk_low <- check_pk_target(pk$pk_target, pk$pk_low)
      pk_cut <- (pk$pk_target + pk$pk_low) / 2
      pk_part <- list(pk_target = as.numeric(pk$pk_target),
                      pk_cut = as.numeric(pk_cut),
                      cutoff_eli_pk = as.numeric(pk$cutoff_eli_pk),
                      n_eli_pk = as.integer(pk$n_eli_pk))
    }
    res <- tite_boin12_next_cpp(input, patients, as.numeric(time),
                                as.integer(n_doses), pk_part)
  }

  data <- res$data
  label <- function(cell) dose_next_label(cell, if (comb) dims)
  here <- label(current)
  next_dose <- sort(unique(res$`next`[!is.na(res$`next`)]))
  stopped <- !res$waiting && length(next_dose) == 0L
  phat <- if (comb) res$phat else data$pt[current]
  note <- NA_character_
  if (res$waiting) {
    reason <- next_dose_waiting(res$done, data$n[current], share, here)
  } else {
    lower <- phat >= des$lambda_d
    pair <- phat > des$lambda_e && data$n[current] >= rules$n_star
    text <- next_dose_interval_rule(
      phat, if (lower) -1L else if (phat <= des$lambda_e) 1L else 0L,
      des$lambda_e, des$lambda_d, c("lambda_e", "lambda_d"), here,
      open_upper = FALSE
    )
    explore <- !comb && data$n[current] >= rules$n_explore && !lower &&
      current < n_doses && data$n[current + 1L] == 0L &&
      data$admissible[current + 1L] &&
      (rules$explore_from == "any" || data$admissible[current])
    if (comb) {
      cells <- if (lower) {
        integer(0)
      } else {
        comb_neighbors(current, dims, lower_only = pair)
      }
    } else {
      low <- current - 1L
      if (!is.null(pk)) {
        reaches <- !is.na(res$pk_mean) & res$pk_mean > pk_cut * (1 + 1e-10)
        if (reaches[current] && any(reaches[seq_len(current)])) {
          low <- min(low, which(reaches)[1L])
        }
      }
      top <- if (lower) current - 1L else if (pair) current else current + 1L
      cells <- if (low > top) integer(0) else low:top
      cells <- cells[cells >= 1L & cells <= n_doses]
    }
    allowed <- cells[data$admissible[cells]]
    below <- if (comb) {
      grid <- seq_len(n_doses) - 1L
      which(grid %% dims[1L] <= (current - 1L) %% dims[1L] &
              grid %/% dims[1L] <= (current - 1L) %/% dims[1L] &
              grid != current - 1L)
    } else {
      seq_len(current - 1L)
    }
    if (explore) {
      reason <- paste0(text, ", at least 'n_explore' = ", rules$n_explore,
                       " patients have been treated there and the next ",
                       "higher dose has not been tried: it is explored.")
    } else if (lower && is.null(pk) && !any(data$admissible[below])) {
      reason <- paste0(text, ": the rule calls for a lower ",
                       if (comb) "combination." else "dose.")
    } else if (lower && comb) {
      reason <- paste0(text, ": the highest admissible combination with both ",
                       "levels at most those of ", here, " is next.")
    } else if (lower && is.null(pk)) {
      reason <- paste0(text, ": the highest admissible dose below it is next.")
    } else {
      reason <- paste0(
        text, if (pair) {
          paste0(", with at least 'n_star' = ", rules$n_star, " patients")
        },
        if (length(cells) == 0L) {
          ": there is no lower dose."
        } else {
          paste0(": of ", dose_next_series(cells, if (comb) dims),
                 ", the admissible one with the highest desirability is ",
                 "next.")
        }
      )
    }
    chosen <- if (lower && comb) TRUE else next_dose %in% allowed
    if (!explore && !stopped && !all(chosen) && !(lower && is.null(pk))) {
      note <- paste("None of these doses is admissible, so the nearest",
                    "admissible dose is next.")
    }
    if (lower && !stopped && any(next_dose == current)) {
      note <- paste("No lower dose is admissible, so the current dose is",
                    "given again.")
    }
    # The nearest admissible dose can lie above a dose with a high DLT rate.
    if (lower && !stopped && !all(next_dose %in% c(below, current))) {
      note <- paste0(
        if (comb) "No such combination" else "No lower dose",
        " is admissible, nor is the current one, so the nearest admissible ",
        if (comb) "combination" else "dose", " is next, although the DLT ",
        "rate at ", here, " is high.",
        if (is.null(pk)) {
          " With no_candidate = \"stop\" the trial stops instead."
        }
      )
    }
    if (!stopped && res$stop_code >= 0L) {
      note <- c(note, paste0(
        "The current dose ties with these doses: if the random choice falls ",
        "on it, the trial stops, because 'n_earlystop' is reached."
      ))
    }
  }

  tried <- data$n > 0L
  doses <- data.frame(n_pts = data$n)
  if (!is.null(settings$window)) {
    doses$n_pending <- next_dose_pending(patients, time, n_doses)
  }
  doses$n_tox <- data$y
  doses$n_resp <- data$x
  doses$tox_rate <- data$pt
  doses$resp_rate <- data$pe
  if (!is.null(pk)) {
    doses$pk_mean <- res$pk_mean
    doses$prob_low <- res$pk_prob_low
  }
  doses$desirability <- data$desirability
  # A dose without patients is not admissible when a lower dose is too toxic.
  doses$excluded <- !data$admissible
  if (!is.null(pk)) doses$excluded <- doses$excluded | res$pk_excluded
  if (!comb) {
    by_pk <- if (is.null(pk)) logical(n_doses) else res$pk_excluded
    toxic <- which(seq_len(n_doses) == res$toxic)
    futile <- which(!data$admissible & !by_pk & seq_len(n_doses) < res$toxic)
    note <- c(note, dose_next_exclusions(toxic, futile, data$n, data$y,
                                         data$x))
    for (dose in which(by_pk)) {
      note <- c(note, paste0(
        "Dose ", dose, " is excluded for its PK values (mean ",
        format(signif(res$pk_mean[dose], 4)), " in ", data$n[dose],
        " patients)."
      ))
    }
  }
  dose_next_object(
    design = design,
    rules = c(
      "target DLT rate" = format(target),
      "lowest response rate" = format(target_resp),
      "DLT rate" = paste0("low at most ", dose_next_number(des$lambda_e),
                          ", high at least ", dose_next_number(des$lambda_d)),
      if (!is.null(pk)) {
        c("mean PK value" = paste("adequate above", format(pk_cut)))
      }
    ),
    current = current,
    next_dose = next_dose,
    doses = doses,
    reason = reason,
    note = c(note, patients$note),
    waiting = res$waiting,
    stop_reason = if (stopped) {
      pkboin12_stop_reasons()[res$stop_code + 1L]
    } else {
      NA_character_
    },
    dims = if (comb) dims,
    settings = c(
      list(target = target, target_resp = target_resp), settings,
      rules[setdiff(names(rules), c("p_saf", "p_tox"))], pk,
      list(p_saf = des$p_saf, p_tox = des$p_tox, lambda_e = des$lambda_e,
           lambda_d = des$lambda_d, u_low = des$u_low,
           u_benchmark = des$u_benchmark, pk_cut = pk_cut)
    )
  )
}
