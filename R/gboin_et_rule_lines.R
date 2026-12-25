#' Decision Rule of the gBOIN-ET and TITE-BOIN-ET Designs in Words
#'
#' @description
#'   Internal helper of the print methods of
#'   \code{\link{gboin_et_decision_table}} and
#'   \code{\link{tite_boin_et_decision_table}}.
#'
#' @return
#'   A character vector of lines.
#'
#' @keywords internal
#' @noRd
gboin_et_rule_lines <- function() {
  c("",
    "High toxicity: de-escalate. Toxicity not high, efficacy high: stay.",
    "Toxicity low, efficacy not high: escalate. Otherwise: the next higher",
    "dose if it has not been tried, or else the dose with the highest efficacy",
    "among the current dose and its neighbors.")
}
