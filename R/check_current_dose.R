#' Check the Current Dose of a Trial
#'
#' @description
#'   Internal validation helper of the functions that give the dose of the next
#'   cohort from the numbers of patients.
#'
#' @param current
#'   Object to check: a dose level, or the levels of two drugs.
#'
#' @param n_pts
#'   Vector or matrix of the numbers of patients at every dose.
#'
#' @return
#'   The index of the dose in \code{n_pts}, invisibly; an error when the check
#'   fails.
#'
#' @keywords internal
#' @noRd
check_current_dose <- function(current, n_pts) {
  dims <- if (is.matrix(n_pts)) dim(n_pts) else length(n_pts)
  if (!is.numeric(current) || length(current) != length(dims) ||
      any(!is.finite(current)) || any(current != round(current)) ||
      any(current < 1) || any(current > dims)) {
    stop("'current' must give ",
         if (length(dims) == 1L) {
           "a dose level"
         } else {
           "the dose levels of drug A and drug B"
         }, " of the trial", call. = FALSE)
  }
  cell <- current[1L] + if (length(dims) == 2L) {
    dims[1L] * (current[2L] - 1L)
  } else {
    0L
  }
  if (n_pts[cell] == 0) {
    stop("no patient has been treated at the 'current' dose", call. = FALSE)
  }
  invisible(as.integer(cell))
}
