#' Name the Drug-Combination Design of a Result
#'
#' @description
#'   The name that the print methods and \code{\link{oc_results}} give to a
#'   result of \code{\link{sim_comb_boin}}: the BOIN drug-combination design of
#'   Lin and Yin (2017), BOIN-CS when only a selected set of combinations
#'   belongs to the trial, and BOIN-CE when a de-escalation also explores
#'   untried combinations. Internal.
#'
#' @param settings
#'   The \code{settings} of a \code{comb_boin_trials} or \code{comb_boin_oc}
#'   object. Those of version 2.3.0 and earlier have no \code{dose_set}.
#'
#' @return
#'   A character string.
#'
#' @keywords internal
#' @noRd
comb_design_name <- function(settings) {
  if (isTRUE(settings$explore_deescalation)) {
    "BOIN-CE drug-combination"
  } else if (!is.null(settings$dose_set) && !all(settings$dose_set)) {
    "BOIN-CS drug-combination"
  } else {
    "BOIN drug-combination"
  }
}
