#' Round a Boundary of the BOIN-ET Design to the Side of Its Rule
#'
#' @description
#'   Internal helper of \code{\link{boin_et_boundary}}. The steps of
#'   \code{seq()} leave rounding errors in the grid values, which can put an
#'   observed rate equal to a boundary on the wrong side of it. The value is
#'   rounded to ten decimals, away from the rates that the rule counts as
#'   beyond the boundary, so that an equal rate is treated as equal also when
#'   its decimals do not end, as for 2 / 15.
#'
#' @param x
#'   Numeric scalar. The grid value.
#'
#' @param upper
#'   Logical scalar. \code{TRUE} for a boundary that the rule compares by
#'   "at least" and that is rounded down, \code{FALSE} for one compared by "at
#'   most" and rounded up.
#'
#' @return
#'   A numeric scalar within \code{1e-10} of \code{x}.
#'
#' @keywords internal
#' @noRd
boin_et_round_boundary <- function(x, upper) {
  # A value of ten decimals up to rounding errors is kept.
  scaled <- round(x * 1e10, 3)
  (if (upper) floor(scaled) else ceiling(scaled)) / 1e10
}
