#' A Combination and Its Neighbors
#'
#' @description
#'   Internal helper of \code{boin12_next_dose()}.
#'
#' @param cell
#'   Integer scalar. Index of the combination, counted by column from 1.
#'
#' @param dims
#'   Integer vector of length two. Numbers of levels of the two drugs.
#'
#' @param lower_only
#'   Logical scalar. Leave out the neighbors one level higher.
#'
#' @return
#'   An increasing integer vector of indices.
#'
#' @keywords internal
#' @noRd
comb_neighbors <- function(cell, dims, lower_only = FALSE) {
  a <- (cell - 1L) %% dims[1L] + 1L
  b <- (cell - 1L) %/% dims[1L] + 1L
  step_a <- c(0L, -1L, 0L, if (!lower_only) c(1L, 0L))
  step_b <- c(0L, 0L, -1L, if (!lower_only) c(0L, 1L))
  inside <- a + step_a >= 1L & a + step_a <= dims[1L] &
    b + step_b >= 1L & b + step_b <= dims[2L]
  sort((a + step_a + dims[1L] * (b + step_b - 1L))[inside])
}
