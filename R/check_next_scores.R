#' Check the Scores of the Categories of an Outcome
#'
#' @description
#'   Internal validation helper of \code{\link{gboin_et_next}} and
#'   \code{\link{tite_gboin_et_next}}.
#'
#' @param score
#'   Object to check.
#'
#' @param name
#'   Character scalar. Name of the argument, used in the message.
#'
#' @return
#'   \code{NULL}, invisibly; an error when the check fails.
#'
#' @keywords internal
#' @noRd
check_next_scores <- function(score, name) {
  if (!is.numeric(score) || length(score) < 2L || any(!is.finite(score)) ||
      any(score < 0) || max(score) <= 0) {
    stop("'", name, "' must hold one non-negative score for each category ",
         "(at least two), not all zero", call. = FALSE)
  }
  invisible(NULL)
}
