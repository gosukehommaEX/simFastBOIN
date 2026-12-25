#' Effective Numbers of Patients
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort
#'   from the times of a running trial. A patient whose assessment is
#'   completed counts as 1 and a pending one as the fraction of the window
#'   followed.
#'
#' @param patients
#'   List returned by \code{next_dose_patients()}.
#'
#' @param end
#'   Numeric vector. End of the assessment of every patient.
#'
#' @param time
#'   Numeric scalar. The time of the decision.
#'
#' @param length_window
#'   Numeric scalar. Length of the assessment.
#'
#' @param n_doses
#'   Integer scalar. Number of doses or combinations.
#'
#' @return
#'   A numeric vector with one value per dose, 0 without patients.
#'
#' @keywords internal
#' @noRd
next_dose_effective_n <- function(patients, end, time, length_window,
                                  n_doses) {
  share <- ifelse(end <= time, 1, (time - patients$enter) / length_window)
  as.numeric(tapply(share, factor(patients$dose + 1L, seq_len(n_doses)), sum,
                    default = 0))
}
