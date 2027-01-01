#' Check the Design Arguments of a Simulation over Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}.
#'
#' @param args List of the arguments given through \code{...}.
#' @param des Result of \code{random_design()}.
#'
#' @return \code{args}, invisibly. Stops when an argument cannot be used.
#'
#' @noRd
random_check_args <- function(args, des) {
  given <- names(args)
  if (length(args) > 0L && (is.null(given) || any(!nzchar(given)))) {
    stop("the arguments of the design must be named", call. = FALSE)
  }
  if (anyDuplicated(given)) {
    stop("argument '", given[anyDuplicated(given)], "' is given twice",
         call. = FALSE)
  }
  if (any(given %in% des$truth)) {
    stop("the true values belong in 'scenarios', not in '",
         given[given %in% des$truth][1L], "'", call. = FALSE)
  }
  known <- setdiff(names(formals(des$fun)),
                   c(des$truth, "verbose", "overdose_cutoff"))
  if (any(!given %in% known)) {
    stop("'", given[!given %in% known][1L], "' is not an argument that can ",
         "be passed to ", des$name, "()", call. = FALSE)
  }
  invisible(args)
}
