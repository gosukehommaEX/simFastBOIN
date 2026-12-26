#' Say Which Data Exclude the Doses of a Trial
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort of
#'   a trial of one drug.
#'
#' @param toxic
#'   Integer vector. The doses whose own DLT data exclude them.
#'
#' @param futile
#'   Integer vector. The doses that the response data exclude.
#'
#' @param n
#'   Integer vector. Number of patients at every dose.
#'
#' @param events,responses
#'   Numeric vectors. Numbers of DLTs and of responses at every dose or, with
#'   \code{graded}, the mean scores.
#'
#' @param pending,pending_resp
#'   Integer vectors or \code{NULL}. Patients at every dose whose DLTs, or
#'   whose responses, are still assessed, where the rule of the design counts
#'   them as without an event.
#'
#' @param graded
#'   Logical scalar. Whether the outcomes are scores.
#'
#' @param upward
#'   Logical scalar. Whether every dose above an excluded one is excluded too.
#'
#' @return
#'   A character vector with one sentence per reason, \code{NA} when no dose is
#'   excluded.
#'
#' @keywords internal
#' @noRd
dose_next_exclusions <- function(toxic, futile, n, events, responses,
                                 pending = NULL, pending_resp = NULL,
                                 graded = FALSE, upward = TRUE) {

  describe <- function(dose, count, event, open) {
    patients <- paste(n[dose], if (n[dose] == 1L) "patient" else "patients")
    text <- if (graded) {
      paste0("a mean ", event, " score of ", dose_next_number(count[dose]),
             " in ", patients)
    } else {
      paste0(count[dose], " ", event, if (count[dose] != 1) "s", " in ",
             patients)
    }
    if (!is.null(open) && open[dose] > 0L) {
      text <- paste0(text, ", ", open[dose], " of them still under ",
                     "assessment and counted as without a ", event)
    }
    paste0(" (", text, ")")
  }
  n_doses <- length(n)
  out <- character(0)
  if (upward && length(toxic) > 0L) {
    toxic <- min(toxic)
    futile <- futile[futile < toxic]
  }
  for (dose in toxic) {
    out <- c(out, paste0(
      "Dose ", dose, " is excluded for its ",
      if (graded) "toxicity" else "DLT", " data",
      describe(dose, events, if (graded) "toxicity" else "DLT", pending),
      if (upward && dose < n_doses) ", and so is every higher dose", "."
    ))
  }
  for (dose in futile) {
    out <- c(out, paste0(
      "Dose ", dose, " is excluded for its ",
      if (graded) "efficacy" else "response", " data",
      describe(dose, responses, if (graded) "efficacy" else "response",
               pending_resp), "."
    ))
  }
  if (length(out) == 0L) NA_character_ else out
}
