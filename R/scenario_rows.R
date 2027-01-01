#' True Values of All Scenarios of a Simulation
#'
#' @description
#'   Internal helper of the simulation functions. The engines take the true
#'   values of the doses as a matrix with one row per scenario and simulate
#'   the same number of consecutive trials for each row.
#'   \code{\link{sim_random_scenarios}} calls the simulation function of a
#'   design with the true values of the first scenario and attaches the matrix
#'   of all scenarios to them as the attribute \code{"scenario_rows"}. Without
#'   the attribute, the usual case, the matrix has a single row.
#'
#' @param x Numeric vector or matrix of true values as given by the user.
#'
#' @return
#'   Numeric matrix with one row per scenario and one column per element of
#'   \code{x}, a matrix \code{x} column by column.
#'
#' @noRd
scenario_rows <- function(x) {
  rows <- attr(x, "scenario_rows", exact = TRUE)
  if (is.null(rows)) matrix(as.numeric(x), nrow = 1L) else rows
}
