#' Check the Quantities to Show
#'
#' @description
#'   Internal helper of the methods for \code{\link{oc_compare}} and
#'   \code{\link{oc_difference}}.
#'
#' @param metrics The argument \code{metrics} of the method.
#'
#' @return \code{TRUE}, invisibly. Stops when a quantity does not exist.
#'
#' @noRd
oc_check_metrics <- function(metrics) {
  known <- names(oc_metric_labels())
  if (!is.character(metrics) || length(metrics) == 0L ||
      !all(metrics %in% known)) {
    stop("'metrics' must name columns among ",
         paste0("'", known, "'", collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}
