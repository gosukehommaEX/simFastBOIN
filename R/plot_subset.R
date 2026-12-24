#' Select the Levels Drawn by a Plot Method
#'
#' @description
#'   Check an argument that picks numbers of patients, doses or other whole
#'   numbers among those of a table, and return them sorted.
#'
#' @param value
#'   The argument, \code{NULL} for every level.
#'
#' @param name
#'   The name of the argument, for the messages.
#'
#' @param available
#'   Integer vector of the levels of the table.
#'
#' @param cohort_size
#'   \code{NULL}, or a cohort size whose multiples are kept.
#'
#' @return
#'   Integer vector.
#'
#' @keywords internal
#' @noRd
plot_subset <- function(value, name, available, cohort_size = NULL) {
  available <- sort(unique(as.integer(available)))
  if (is.null(value)) {
    value <- available
  } else {
    if (!is.numeric(value) || length(value) < 1L || any(!is.finite(value)) ||
        any(value != round(value))) {
      stop("'", name, "' must contain whole numbers", call. = FALSE)
    }
    absent <- setdiff(value, available)
    if (length(absent) > 0L) {
      stop("'", name, "' contains values that are not in the table: ",
           paste(absent, collapse = ", "), call. = FALSE)
    }
    value <- sort(unique(as.integer(value)))
  }
  if (!is.null(cohort_size)) {
    check_count(cohort_size, "cohort_size", 1L)
    value <- value[value %% as.integer(cohort_size) == 0L]
    if (length(value) == 0L) {
      stop("no number of patients in the table is a multiple of ",
           "'cohort_size'", call. = FALSE)
    }
  }
  value
}
