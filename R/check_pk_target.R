#' Check the Target and the Inadequate PK Value
#'
#' @param pk_target Target of the mean PK value.
#' @param pk_low Inadequate mean PK value, or \code{NULL} for
#'   \code{0.6 * pk_target}.
#'
#' @return The inadequate PK value.
#'
#' @noRd
check_pk_target <- function(pk_target, pk_low = NULL) {
  if (!is.numeric(pk_target) || length(pk_target) != 1L ||
      !is.finite(pk_target) || pk_target <= 0) {
    stop("'pk_target' must be a single positive number", call. = FALSE)
  }
  if (is.null(pk_low)) pk_low <- 0.6 * pk_target
  if (!is.numeric(pk_low) || length(pk_low) != 1L || !is.finite(pk_low) ||
      pk_low < 0 || pk_low >= pk_target) {
    stop("'pk_low' must be a single non-negative number below 'pk_target'",
         call. = FALSE)
  }
  pk_low
}
