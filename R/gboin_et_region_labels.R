#' Legend of the Regions of the gBOIN-ET and TITE-BOIN-ET Decision Tables
#'
#' @description
#'   Internal helper of \code{\link{plot.gboin_et_decision_table}} and
#'   \code{\link{plot.tite_boin_et_decision_table}}.
#'
#' @return
#'   A named character vector.
#'
#' @keywords internal
#' @noRd
gboin_et_region_labels <- function() {
  c(
    tox_low = "Low toxicity: escalate unless the efficacy is high",
    tox_middle = paste("Toxicity neither low nor high: the efficacy decides",
                       "among the current dose and its neighbors"),
    tox_high = "High toxicity: de-escalate",
    resp_low = "Efficacy not high",
    resp_high = "High efficacy: stay unless the toxicity is high",
    excluded = "The dose is excluded"
  )
}
