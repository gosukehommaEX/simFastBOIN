#' Fixed Positions of the Correct Doses
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}.
#'
#' @param scenarios As in \code{\link{sim_random_scenarios}}.
#'
#' @return
#'   The level of the correct dose of every scenario when the levels took
#'   turns (\code{balanced = TRUE}), otherwise \code{NULL}.
#'
#' @noRd
random_strata <- function(scenarios) {
  if (!inherits(scenarios, "random_scenarios") ||
      !isTRUE(scenarios$settings$balanced)) {
    return(NULL)
  }
  if (is.null(scenarios$obd)) scenarios$mtd else scenarios$obd
}
