#' Check the Common Arguments of the Plot Methods
#'
#' @description
#'   Stop when \pkg{ggplot2} is not installed, when \code{text_size} is not a
#'   single positive number or when \code{colors} does not name every color
#'   of the figure, and return the colors in the order of the defaults.
#'
#' @param text_size
#'   Argument \code{text_size} of a plot method.
#'
#' @param colors
#'   Argument \code{colors} of a plot method, \code{NULL} for the defaults.
#'
#' @param defaults
#'   Named character vector of the default colors.
#'
#' @return
#'   Named character vector of colors.
#'
#' @keywords internal
#' @noRd
plot_setup <- function(text_size, colors, defaults) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is needed to plot a decision table", call. = FALSE)
  }
  if (!is.numeric(text_size) || length(text_size) != 1L ||
      !is.finite(text_size) || text_size <= 0) {
    stop("'text_size' must be a single positive number", call. = FALSE)
  }
  if (is.null(colors)) return(defaults)
  if (!is.character(colors) || !all(names(defaults) %in% names(colors))) {
    stop("'colors' must be a character vector named ",
         paste0("'", names(defaults), "'", collapse = ", "), call. = FALSE)
  }
  colors[names(defaults)]
}
