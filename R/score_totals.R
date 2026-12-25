#' Attainable Totals of Scores
#'
#' @description
#'   Internal helper of \code{\link{gboin_boundary}},
#'   \code{\link{gboin_et_decision_table}} and
#'   \code{\link{tite_boin_et_decision_table}}. Totals that the scores of
#'   patients can give after one more patient.
#'
#' @param totals
#'   Numeric vector. Totals that can occur before the patient, 0 for the first
#'   one.
#'
#' @param score
#'   Numeric vector. Score of each category.
#'
#' @return
#'   A sorted numeric vector without duplicates.
#'
#' @keywords internal
#' @noRd
score_totals <- function(totals, score) {
  sort(unique(round(as.vector(outer(totals, score, "+")), 10)))
}
