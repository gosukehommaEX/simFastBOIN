#' Axis Breaks at Whole Numbers
#'
#' @param limits
#'   Numeric vector of the two limits of an axis.
#'
#' @return
#'   Numeric vector of whole numbers, every one when there are at most 13 and
#'   spaced ones otherwise.
#'
#' @keywords internal
#' @noRd
plot_whole_breaks <- function(limits) {
  whole <- seq(ceiling(limits[1L]), floor(limits[2L]))
  if (length(whole) <= 13L) return(whole)
  breaks <- pretty(limits)
  breaks[breaks == round(breaks) & breaks >= limits[1L] & breaks <= limits[2L]]
}
