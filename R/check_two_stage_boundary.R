#' Check the Stopping Boundaries of Stage 2
#'
#' @description
#'   Accept the result of \code{\link{two_stage_boundary}} or a data frame
#'   with the same columns. Internal.
#'
#' @param boundary The argument of \code{\link{sim_two_stage_bf_boin_et}}.
#'
#' @return The data frame of boundaries with integer columns.
#'
#' @noRd
check_two_stage_boundary <- function(boundary) {
  if (inherits(boundary, "two_stage_boundary")) return(boundary$boundary)
  columns <- c("n", "futility_resp", "futility_tox", "efficacy_resp",
               "efficacy_tox")
  if (!is.data.frame(boundary) || !all(columns %in% names(boundary)) ||
      nrow(boundary) == 0L) {
    stop("'boundary' must be the result of two_stage_boundary() or a data ",
         "frame with the columns ", paste(columns, collapse = ", "),
         call. = FALSE)
  }
  out <- as.data.frame(boundary)[columns]
  out$n <- check_looks(out$n, "boundary$n")
  for (nm in columns[-1L]) {
    value <- out[[nm]]
    if (!is.numeric(value) || any(!is.finite(value)) ||
        any(value != round(value))) {
      stop("'boundary$", nm, "' must hold whole numbers", call. = FALSE)
    }
    out[[nm]] <- as.integer(value)
  }
  if (any(out$efficacy_resp <= out$futility_resp) ||
      any(out$efficacy_tox >= out$futility_tox)) {
    stop("a dose cannot reach the futility and the efficacy boundary of ",
         "'boundary' at the same look", call. = FALSE)
  }
  rownames(out) <- NULL
  out
}
