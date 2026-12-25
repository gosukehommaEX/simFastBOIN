#' Names of Several Doses in a Sentence
#'
#' @description
#'   Internal helper of the functions that return an object of class
#'   \code{dose_next}.
#'
#' @param cell
#'   Integer vector of indices, starting at 1.
#'
#' @param dims
#'   \code{NULL} for one drug, or the numbers of dose levels of the two drugs.
#'
#' @return
#'   A character scalar such as \code{"dose 2"}, \code{"doses 1, 2 and 3"} or
#'   \code{"A1B1 and A2B1"}.
#'
#' @keywords internal
#' @noRd
dose_next_series <- function(cell, dims = NULL) {
  n <- length(cell)
  if (n == 1L) return(dose_next_label(cell, dims))
  words <- if (is.null(dims)) cell else dose_next_label(cell, dims)
  paste0(if (is.null(dims)) "doses ", paste(words[-n], collapse = ", "),
         " and ", words[n])
}
