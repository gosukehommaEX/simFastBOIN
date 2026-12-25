#' Check the Cutoffs of the PoP Design
#'
#' @description
#'   Validate the cutoffs of the predictive Bayes factor. Internal.
#'
#' @param cutoff_transition,cutoff_exclusion
#'   The cutoffs, see \code{\link{pop_boundary}}.
#'
#' @return
#'   \code{TRUE}, invisibly. Stops when a cutoff is not valid.
#'
#' @keywords internal
#' @noRd
pop_check_cutoffs <- function(cutoff_transition, cutoff_exclusion) {
  if (!is.numeric(cutoff_transition) || length(cutoff_transition) != 1L ||
      !is.finite(cutoff_transition) || cutoff_transition <= 0) {
    stop("'cutoff_transition' must be a single positive number",
         call. = FALSE)
  }
  if (!is.numeric(cutoff_exclusion) || length(cutoff_exclusion) != 1L ||
      !is.finite(cutoff_exclusion) || cutoff_exclusion < 0) {
    stop("'cutoff_exclusion' must be a single number of at least 0",
         call. = FALSE)
  }
  if (cutoff_exclusion >= cutoff_transition) {
    stop("'cutoff_exclusion' must be below 'cutoff_transition'",
         call. = FALSE)
  }
  invisible(TRUE)
}
