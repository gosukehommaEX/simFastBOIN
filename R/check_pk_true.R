#' Check the True Mean PK Values of the Doses
#'
#' @param pk_true Vector of the true mean PK values.
#' @param n_doses Number of doses.
#'
#' @return \code{NULL}, invisibly; an error when the values are not valid.
#'
#' @noRd
check_pk_true <- function(pk_true, n_doses) {
  if (!is.numeric(pk_true) || length(pk_true) != n_doses ||
      any(!is.finite(pk_true)) || any(pk_true <= 0) ||
      is.unsorted(pk_true)) {
    stop("'pk_true' must hold one positive mean PK value per dose in ",
         "'p_true', in non-decreasing order", call. = FALSE)
  }
  invisible(NULL)
}
