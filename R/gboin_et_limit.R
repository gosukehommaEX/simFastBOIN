#' Limit at Which an Exclusion Rule Changes
#'
#' @description
#'   Internal helper of \code{\link{gboin_et_decision_table}} for the figure:
#'   the total normalized score at which a function that is monotone in it
#'   changes its sign.
#'
#' @param f
#'   Function of the total score.
#'
#' @param n
#'   Numeric scalar. Number of patients, the largest total normalized score.
#'
#' @return
#'   A numeric scalar, \code{NA} when the sign does not change.
#'
#' @keywords internal
#' @noRd
gboin_et_limit <- function(f, n) {
  if (f(0) * f(n) >= 0) return(NA_real_)
  stats::uniroot(f, c(0, n), tol = 1e-12)$root
}
