#' Check the Patients Given to a Function for the Next Dose
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort
#'   from the times of a running trial, such as
#'   \code{\link{bf_boin_et_next}}. Orders the patients by arrival, leaves out
#'   those who arrive after \code{time} and finds the end of every assessment
#'   and the events observed by \code{time}.
#'
#' @param patients
#'   Data frame with the columns \code{dose}, or \code{dose_a} and
#'   \code{dose_b}, \code{cohort}, \code{enter}, \code{tox_time} and
#'   \code{resp_time}.
#'
#' @param time
#'   Numeric scalar. The time of the decision.
#'
#' @param window,resp_window
#'   Numeric scalars. Lengths of the assessments of DLTs and of responses.
#'
#' @param dims
#'   Integer vector. Number of doses, or the numbers of levels of two drugs.
#'
#' @param backfill
#'   Logical scalar. Whether the design backfills patients.
#'
#' @param columns
#'   Character vector. Further numeric columns that the design needs.
#'
#' @return
#'   A list with one vector per patient: \code{dose} (0-based, by column for
#'   two drugs), \code{cohort} (0 for a backfilled patient), \code{enter},
#'   \code{end_tox}, \code{end_resp}, \code{dlt}, \code{resp} and the
#'   further columns; and \code{note}, a sentence with the numbers of patients
#'   and events that do not count, or \code{NA}.
#'
#' @keywords internal
#' @noRd
next_dose_patients <- function(patients, time, window, resp_window, dims,
                               backfill = FALSE, columns = character(0)) {

  for (arg in c("window", "resp_window")) {
    value <- get(arg)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value <= 0) {
      stop("'", arg, "' must be a single positive number", call. = FALSE)
    }
  }
  if (!is.numeric(time) || length(time) != 1L || !is.finite(time)) {
    stop("'time' must be a single number", call. = FALSE)
  }
  out <- next_dose_cohorts(patients, dims, c("enter", columns), backfill,
                           time = time)
  for (arg in c("tox_time", "resp_time")) {
    if (!arg %in% names(patients)) {
      stop("'patients' must have a column '", arg, "'", call. = FALSE)
    }
    event <- patients[[arg]]
    if (!is.numeric(event) && !all(is.na(event))) {
      stop("the column '", arg, "' of 'patients' must hold numbers, or NA ",
           "without an event", call. = FALSE)
    }
  }
  # An event counts when it falls in the window and has occurred by 'time'.
  ends <- function(event, length_window) {
    event <- as.numeric(event)[out$row]
    if (any(!is.na(event) & event < out$enter)) {
      stop("an event in 'patients' is earlier than the entry of its patient",
           call. = FALSE)
    }
    close <- out$enter + length_window
    tol <- 1e-9 * pmax(1, abs(close))
    seen <- !is.na(event) & event <= time + tol & event <= close + tol
    end <- ifelse(seen, pmin(event, close), close)
    # An assessment that ends at 'time' up to rounding has ended.
    end[abs(end - time) <= tol] <- time
    late <- !is.na(event) & event > close + tol
    list(end = end, seen = seen, after_window = sum(late),
         after_time = sum(!is.na(event) & !seen & !late))
  }
  tox <- ends(patients$tox_time, window)
  resp <- ends(patients$resp_time, resp_window)
  out$end_tox <- tox$end
  out$end_resp <- resp$end
  out$dlt <- as.integer(tox$seen)
  out$resp <- as.integer(resp$seen)

  # What the user gave without an effect on the decision.
  some <- function(k, what, where) {
    if (k > 0L) paste0(k, " ", what, if (k > 1L) "s", " ", where)
  }
  left_out <- c(
    some(nrow(patients) - length(out$row), "patient",
         "who entered after 'time'"),
    some(tox$after_window, "DLT", "after the end of the DLT window"),
    some(resp$after_window, "response", "after the end of the response window"),
    some(tox$after_time, "DLT", "after 'time'"),
    some(resp$after_time, "response", "after 'time'")
  )
  out$note <- if (is.null(left_out)) {
    NA_character_
  } else {
    paste0("Not counted: ", paste(left_out, collapse = ", "), ".")
  }
  out
}
