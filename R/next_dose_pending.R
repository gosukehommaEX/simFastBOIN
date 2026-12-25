#' Numbers of Patients Still Under Assessment
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort
#'   from the times of a running trial.
#'
#' @param patients
#'   List returned by \code{next_dose_patients()}.
#'
#' @param time
#'   Numeric scalar. The time of the decision.
#'
#' @param n_doses
#'   Integer scalar. Number of doses or combinations.
#'
#' @param response
#'   Logical scalar. Count the patients whose response is still assessed as
#'   well.
#'
#' @return
#'   An integer vector with one value per dose.
#'
#' @keywords internal
#' @noRd
next_dose_pending <- function(patients, time, n_doses, response = TRUE) {
  open <- patients$end_tox > time
  if (response) open <- open | patients$end_resp > time
  tabulate(patients$dose[open] + 1L, nbins = n_doses)
}
