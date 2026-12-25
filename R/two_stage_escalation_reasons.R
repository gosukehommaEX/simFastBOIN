#' Why the Escalation of the Two-Stage Design Ends
#'
#' @description
#'   Internal helper of \code{\link{sim_two_stage_bf_boin_et}} and
#'   \code{\link{two_stage_bf_boin_et_next}}.
#'
#' @return
#'   Character vector in the order of the codes of the C++ core.
#'
#' @keywords internal
#' @noRd
two_stage_escalation_reasons <- function() {
  c("no_admissible_dose", "n_escalation", "n_earlystop", "top_dose_excluded")
}
