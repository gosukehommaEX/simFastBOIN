#' Sentence on the Patients of the Last Cohort Under Assessment
#'
#' @description
#'   Internal helper of the designs with backfilling whose next cohort waits
#'   for the DLT assessments of the last one.
#'
#' @param patients
#'   List returned by \code{next_dose_patients()}.
#'
#' @param time
#'   Numeric scalar. The time of the decision.
#'
#' @param current
#'   Character scalar. Name of the current dose.
#'
#' @return
#'   A character scalar.
#'
#' @keywords internal
#' @noRd
next_dose_dlt_pending <- function(patients, time, current) {
  in_last <- patients$cohort == max(patients$cohort)
  pending <- sum(patients$end_tox[in_last] > time)
  paste0(pending, " of the ", sum(in_last), " patients of the last cohort at ",
         current, if (pending == 1L) " is" else " are",
         " still under assessment for DLTs.")
}
