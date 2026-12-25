#' Check That the Truth Fits the Designs
#'
#' @description
#'   Internal helper of \code{\link{oc_compare}} and
#'   \code{\link{oc_difference}}.
#'
#' @param truth The result of \code{\link{oc_scenarios}}.
#' @param sets The result of \code{oc_collect()}.
#'
#' @return \code{TRUE}, invisibly. Stops when \code{truth} is not for the same
#'   kind and number of doses, or has no response probabilities although a
#'   design selects an OBD.
#'
#' @noRd
oc_check_truth <- function(truth, sets) {
  type <- sets[[1L]]$type
  if (type != attr(truth, "type")) {
    stop("the designs and 'truth' must be both for a single agent or both ",
         "for a drug combination", call. = FALSE)
  }
  n_cells <- length(sets[[1L]]$scenarios[[1L]]$sel)
  if (n_cells != prod(attr(truth, "dims"))) {
    stop("the designs and 'truth' must have the same number of doses",
         call. = FALSE)
  }
  for (set in sets) {
    if (set$target_type == "OBD" && !"true_obd" %in% names(truth)) {
      stop("design '", set$design, "' selects an OBD, so 'truth' needs ",
           "response probabilities", call. = FALSE)
    }
  }
  invisible(TRUE)
}
