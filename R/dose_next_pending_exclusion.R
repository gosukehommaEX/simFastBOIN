#' Say Which Dose the Next Decision Would Exclude for Its DLT Data
#'
#' @description
#'   Internal helper of the functions for the designs that apply their
#'   exclusion rules at a decision only, for the time before that decision.
#'
#' @param excluded
#'   Logical vector. The doses excluded so far.
#'
#' @param tox_ok
#'   Matrix with one row per number of DLTs, from 0, and one column per number
#'   of patients, from 0: 0 where the DLT data exclude a dose.
#'
#' @param n,y
#'   Integer vectors. Patients and DLTs observed at every dose.
#'
#' @param n_elimination
#'   Integer scalar. Patients that a dose needs before it can be excluded.
#'
#' @return
#'   A character scalar, \code{NA} when the data exclude no further dose.
#'
#' @keywords internal
#' @noRd
dose_next_pending_exclusion <- function(excluded, tox_ok, n, y,
                                        n_elimination) {
  ok <- tox_ok[cbind(y + 1L, n + 1L)] == 1L
  dose <- match(TRUE, !excluded & n >= n_elimination & !ok)
  if (is.na(dose)) return(NA_character_)
  paste0("The DLT data observed so far, ", y[dose], " DLTs in ", n[dose],
         " patients at dose ", dose, ", would exclude it",
         if (dose < length(n)) " and every higher dose",
         " at the next decision",
         if (dose == 1L) ", which would end the trial", ".")
}
