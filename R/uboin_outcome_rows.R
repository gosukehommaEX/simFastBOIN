#' Outcome Probabilities of U-BOIN for All Scenarios
#'
#' @description
#'   Internal helper of \code{\link{uboin_simulate}}.
#'
#' @param p_outcome
#'   Numeric vector or matrix of outcome probabilities; the index of the
#'   scenario runs fastest, then that of the dose, then that of the outcome.
#'
#' @param n_doses Integer scalar. Number of doses.
#'
#' @return
#'   Numeric matrix with one row per scenario. Its columns hold, dose by dose,
#'   the probabilities of the four outcomes.
#'
#' @noRd
uboin_outcome_rows <- function(p_outcome, n_doses) {
  n_scenarios <- length(p_outcome) %/% (4L * n_doses)
  x <- array(as.numeric(p_outcome), c(n_scenarios, n_doses, 4L))
  matrix(aperm(x, c(1L, 3L, 2L)), nrow = n_scenarios)
}
