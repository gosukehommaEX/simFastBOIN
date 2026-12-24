#' Scenarios of DLT and Response Probabilities and Mean PK Values
#'
#' @description
#'   Internal helper of \code{\link{sim_pkboin12_multi}} and
#'   \code{\link{sim_tite_pkboin12_multi}}. Check a list of scenarios, each a
#'   list with \code{p_true}, \code{p_resp} and \code{pk_true} and optionally a
#'   \code{name}, and give every scenario a name.
#'
#' @param scenarios
#'   A list of scenarios.
#'
#' @return
#'   A list of lists with components \code{name}, \code{p_true},
#'   \code{p_resp} and \code{pk_true}.
#'
#' @noRd
normalize_pk_scenarios <- function(scenarios) {
  has_pk <- is.list(scenarios) && length(scenarios) > 0L &&
    all(vapply(scenarios, function(element) {
      is.list(element) && !is.null(element[["pk_true"]])
    }, logical(1)))
  if (!has_pk) {
    stop("'scenarios' must be a non-empty list, each element a list with ",
         "'p_true', 'p_resp' and 'pk_true'", call. = FALSE)
  }
  out <- normalize_backfill_scenarios(scenarios)
  for (i in seq_along(out)) {
    check_pk_true(scenarios[[i]][["pk_true"]], length(out[[i]]$p_true))
    out[[i]]$pk_true <- scenarios[[i]][["pk_true"]]
  }
  out
}
