#' Doses at Which the Correct Dose of Every Random Scenario Lies
#'
#' @description
#'   Internal helper of \code{\link{random_tox_scenarios}} and
#'   \code{\link{random_tox_resp_scenarios}}.
#'
#' @param n_scenarios,n_doses,balanced As in the callers.
#' @param at \code{NULL} for all doses, or a vector of dose levels.
#' @param name Name of the argument \code{at} in the caller.
#'
#' @return Integer vector with one dose level per scenario.
#'
#' @noRd
random_positions <- function(n_scenarios, n_doses, at, balanced, name) {
  if (is.null(at)) at <- seq_len(n_doses)
  if (!is.numeric(at) || length(at) == 0L || any(!is.finite(at)) ||
      any(at != round(at)) || any(at < 1) || any(at > n_doses) ||
      anyDuplicated(at)) {
    stop("'", name, "' must hold different dose levels from 1 to ", n_doses,
         call. = FALSE)
  }
  at <- as.integer(at)
  if (balanced) return(rep(at, length.out = n_scenarios))
  at[sample.int(length(at), n_scenarios, replace = TRUE)]
}
