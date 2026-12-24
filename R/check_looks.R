#' Check the Numbers of Patients at the Looks
#'
#' @description
#'   Validate the numbers of patients at which the data of a dose are
#'   examined. Internal.
#'
#' @param x The argument.
#' @param name Character scalar. Its name for the error messages.
#'
#' @return The numbers as integers.
#'
#' @noRd
check_looks <- function(x, name) {
  if (!is.numeric(x) || length(x) == 0L || any(!is.finite(x)) ||
      any(x != round(x)) || any(x < 1) || any(diff(x) <= 0)) {
    stop("'", name, "' must hold positive whole numbers in increasing order",
         call. = FALSE)
  }
  as.integer(x)
}
