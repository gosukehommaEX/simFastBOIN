#' Turn Random Scenarios into a List of Scenarios
#'
#' @description
#'   Give scenarios of \code{\link{random_tox_scenarios}} or
#'   \code{\link{random_tox_resp_scenarios}} the form that the \code{_multi}
#'   simulation functions and \code{\link{oc_scenarios}} take, for example to
#'   look at some of them one by one.
#'
#' @param x
#'   An object of class \code{random_scenarios}.
#'
#' @param which
#'   Integer vector. The numbers of the scenarios wanted. Defaults to all.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A list with one element per scenario, named "Scenario 1" and so on, each a
#'   list with \code{p_true} and, when the scenarios have them, \code{p_resp}.
#'
#' @examples
#' scenarios <- random_tox_scenarios(n_scenarios = 100, n_doses = 5,
#'                                   target = 0.30)
#' oc_scenarios(as.list(scenarios, which = 1:3), target = 0.30)
#'
#' @seealso \code{\link{random_tox_scenarios}},
#'   \code{\link{random_tox_resp_scenarios}}
#'
#' @export
as.list.random_scenarios <- function(x, which = seq_len(x$n_scenarios), ...) {
  if (!is.numeric(which) || length(which) == 0L ||
      any(!which %in% seq_len(x$n_scenarios)) || anyDuplicated(which)) {
    stop("'which' must hold different numbers from 1 to ", x$n_scenarios,
         call. = FALSE)
  }
  out <- lapply(which, function(s) {
    one <- list(p_true = unname(x$p_true[s, ]))
    if (!is.null(x$p_resp)) one$p_resp <- unname(x$p_resp[s, ])
    one
  })
  stats::setNames(out, paste("Scenario", which))
}
