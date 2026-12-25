#' Say Why a Design Waits
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort of
#'   the designs that need a share of the patients at the current dose to have
#'   finished both assessments.
#'
#' @param done
#'   Integer scalar. Patients who have finished both assessments.
#'
#' @param n
#'   Integer scalar. Patients at the current dose.
#'
#' @param share
#'   Numeric scalar. The share needed.
#'
#' @param current
#'   Character scalar. Name of the current dose.
#'
#' @return
#'   A character scalar.
#'
#' @keywords internal
#' @noRd
next_dose_waiting <- function(done, n, share, current) {
  paste0(done, " of ", n, " patients at ", current, " ",
         if (done == 1L) "has" else "have", " finished both assessments, and ",
         "the design needs a share of at least ", format(share), ".")
}
