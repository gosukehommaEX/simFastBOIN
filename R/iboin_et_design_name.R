#' Name of an iBOIN-ET Design
#'
#' @param method \code{"joint"} or \code{"marginal"}.
#'
#' @return \code{"J-iBOIN-ET"} or \code{"M-iBOIN-ET"}.
#'
#' @noRd
iboin_et_design_name <- function(method) {
  if (identical(method, "marginal")) "M-iBOIN-ET" else "J-iBOIN-ET"
}
