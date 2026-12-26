#' Round the Limit of a Rule Toward the Side of the Rule
#'
#' @description
#'   Internal helper of the methods for
#'   \code{\link{tite_boin_et_decision_table}}. A value on the given side of
#'   the number returned is also on that side of the limit itself, which
#'   rounding to the nearest number does not ensure.
#'
#' @param value
#'   Numeric vector. The limits.
#'
#' @param up
#'   Logical scalar. \code{TRUE} for lower limits, which are rounded up,
#'   \code{FALSE} for upper limits, which are rounded down.
#'
#' @param digits
#'   Integer scalar. Number of decimals.
#'
#' @return
#'   A character vector.
#'
#' @keywords internal
#' @noRd
safe_decimals <- function(value, up, digits) {
  unit <- 10^digits
  value <- if (up) {
    ceiling(value * unit - 1e-9) / unit
  } else {
    floor(value * unit + 1e-9) / unit
  }
  formatC(value, format = "f", digits = as.integer(digits))
}
