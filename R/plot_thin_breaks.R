#' Choose the Tick Marks of an Axis with Many Values
#'
#' @description
#'   Internal helper of the \code{plot()} methods whose horizontal axis has a
#'   tick mark for every number of patients or events. Leaves out tick marks
#'   when their labels would overlap in a figure of the usual width.
#'
#' @param values
#'   Vector of the values of the axis, in increasing order.
#'
#' @param n_panels
#'   Integer scalar. Number of panels side by side.
#'
#' @param text_size
#'   Numeric scalar. Multiplier of the text sizes.
#'
#' @return
#'   Integer vector with the positions of the values that keep a tick mark:
#'   all of them, or every second, third, ... one.
#'
#' @keywords internal
#' @noRd
plot_thin_breaks <- function(values, n_panels, text_size) {
  # About 110 characters fit across a figure that is 8 inches wide.
  width <- length(values) * n_panels * (max(nchar(values)) + 1) * text_size
  step <- max(1L, as.integer(ceiling(width / 110)))
  seq(min(step, length(values)), length(values), by = step)
}
