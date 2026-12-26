#' Boundaries of the BOIN-ET Design as Computed by the 'boinet' Package
#'
#' @description
#'   Internal helper of the functions with the argument
#'   \code{boinet_compatible}. \code{\link{boin_et_boundary}} rounds the grid
#'   values that it returns to ten decimals; this function gives the values of
#'   the grids themselves, with the rounding errors that decide in 'boinet' on
#'   which side of a boundary an equal rate falls.
#'
#' @param boundary
#'   Object returned by \code{\link{boin_et_boundary}}. Boundaries that were
#'   given instead of searched (\code{prob_incorrect} is \code{NA}) are not
#'   changed.
#'
#' @return
#'   The object with the grid values as \code{lambda1}, \code{lambda2} and
#'   \code{eta1}.
#'
#' @keywords internal
#' @noRd
boin_et_grid_boundary <- function(boundary) {
  if (is.na(boundary$prob_incorrect)) return(boundary)
  nearest <- function(from, to, value) {
    grid <- seq(from, to, by = 0.01)
    grid[which.min(abs(grid - value))]
  }
  boundary$lambda1 <- nearest(boundary$p_saf, boundary$target,
                              boundary$lambda1)
  boundary$lambda2 <- nearest(boundary$target, boundary$p_tox,
                              boundary$lambda2)
  boundary$eta1 <- nearest(boundary$p_saf_resp, boundary$target_resp,
                           boundary$eta1)
  boundary
}
