#' Format a Rate for a Sentence
#'
#' @description
#'   Internal helper of the functions that return an object of class
#'   \code{dose_next}.
#'
#' @param x
#'   Numeric vector.
#'
#' @param digits
#'   Integer scalar. Number of decimals. Defaults to 3.
#'
#' @return
#'   A character vector, with \code{"-"} for a missing value.
#'
#' @keywords internal
#' @noRd
dose_next_number <- function(x, digits = 3) {
  out <- formatC(x, digits = digits, format = "f")
  out[is.na(x)] <- "-"
  out
}
