#' Count the Dose Combinations in a Trial
#'
#' @description
#'   The number of combinations that belong to the trial of a
#'   \code{comb_boin_oc} object: all of the matrix, or those of its
#'   \code{dose_set}. Internal.
#'
#' @param x
#'   An object of class \code{comb_boin_oc}.
#'
#' @return
#'   An integer.
#'
#' @keywords internal
#' @noRd
comb_set_size <- function(x) {
  dose_set <- x$settings$dose_set
  if (is.null(dose_set)) x$n_rows * x$n_cols else sum(dose_set)
}
