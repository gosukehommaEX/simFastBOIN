#' Number of the Reference Design
#'
#' @description
#'   Internal helper of \code{\link{oc_difference}}.
#'
#' @param reference The number or the name of the reference design.
#' @param designs Character vector with the names of the designs.
#'
#' @return Integer scalar. Stops when there is no such design, or only one.
#'
#' @noRd
oc_reference <- function(reference, designs) {
  if (length(designs) < 2L) {
    stop("give at least two design results", call. = FALSE)
  }
  if (is.character(reference)) reference <- match(reference, designs)
  if (!is.numeric(reference) || length(reference) != 1L ||
      !reference %in% seq_along(designs)) {
    stop("'reference' must be the number or the name of one of the designs",
         call. = FALSE)
  }
  as.integer(reference)
}
