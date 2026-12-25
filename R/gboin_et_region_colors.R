#' Colors of the Regions of the gBOIN-ET and TITE-BOIN-ET Decision Tables
#'
#' @description
#'   Internal helper of \code{\link{plot.gboin_et_decision_table}} and
#'   \code{\link{plot.tite_boin_et_decision_table}}. The colors follow
#'   \code{\link{plot.boin_et_decision_table}}: green for an escalation, blue
#'   for a stay and yellow for a de-escalation.
#'
#' @return
#'   A named character vector.
#'
#' @keywords internal
#' @noRd
gboin_et_region_colors <- function() {
  c(tox_low = "#0CA30C", tox_middle = "#E4DAF2", tox_high = "#EDA100",
    resp_low = "#D9D9D9", resp_high = "#2A78D6", excluded = "#D03B3B")
}
