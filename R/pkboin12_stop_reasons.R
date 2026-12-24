#' Stopping Reasons of the PKBOIN-12 Simulations
#'
#' @return Character vector of the reasons, in the order of the stop codes of
#'   the C++ engine.
#'
#' @noRd
pkboin12_stop_reasons <- function() {
  c(boin12_stop_reasons(), "low_exposure")
}
