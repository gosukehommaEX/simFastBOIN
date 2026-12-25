#' Names of Doses or Dose Combinations
#'
#' @description
#'   Internal helper of the functions that return an object of class
#'   \code{dose_next}. Names of the doses with the indices \code{cell}, which
#'   for two drugs count the combinations by column.
#'
#' @param cell
#'   Integer vector of indices, starting at 1.
#'
#' @param dims
#'   \code{NULL} for one drug, or the numbers of dose levels of the two drugs.
#'
#' @return
#'   A character vector such as \code{"dose 2"} or \code{"A1B2"}.
#'
#' @keywords internal
#' @noRd
dose_next_label <- function(cell, dims = NULL) {
  if (is.null(dims)) return(paste("dose", cell))
  paste0("A", (cell - 1L) %% dims[1L] + 1L, "B", (cell - 1L) %/% dims[1L] + 1L)
}
