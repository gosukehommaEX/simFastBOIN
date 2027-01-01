#' Collect Results over the Same Random Scenarios
#'
#' @description
#'   Internal helper of \code{\link{oc_compare}} and
#'   \code{\link{oc_difference}}.
#'
#' @param args List of the arguments of the caller.
#'
#' @return
#'   \code{NULL} when no result comes from \code{\link{sim_random_scenarios}},
#'   otherwise a list with \code{sets}, the results, \code{designs}, their
#'   names, and \code{group}, the groups of the scenarios: the positions of the
#'   correct dose of the first design that selects an OBD, or else of the first
#'   design. Stops when the results do not belong to the same scenarios.
#'
#' @noRd
random_oc_collect <- function(args) {
  is_random <- vapply(args, inherits, logical(1), what = "random_oc")
  if (!any(is_random)) return(NULL)
  if (!all(is_random)) {
    stop("results of sim_random_scenarios() can only be compared with each ",
         "other", call. = FALSE)
  }
  designs <- vapply(args, function(z) z$design, character(1))
  if (!is.null(names(args))) {
    designs <- ifelse(nzchar(names(args)), names(args), designs)
  }
  designs <- unname(designs)
  if (anyDuplicated(designs)) {
    stop("design names must be unique; name the arguments, for example ",
         "oc_compare(A = res_a, B = res_b)", call. = FALSE)
  }
  first <- args[[1L]]
  for (k in seq_along(args)[-1L]) {
    x <- args[[k]]
    if (!identical(dim(x$p_true), dim(first$p_true)) ||
        any(abs(x$p_true - first$p_true) > 1e-10)) {
      stop("designs '", designs[1L], "' and '", designs[k], "' were not ",
           "simulated over the same scenarios", call. = FALSE)
    }
    if (abs(x$overdose_cutoff - first$overdose_cutoff) > 1e-10) {
      stop("designs '", designs[1L], "' and '", designs[k], "' have ",
           "different values of 'overdose_cutoff'", call. = FALSE)
    }
  }
  from <- match("OBD", vapply(args, function(z) z$target_type, character(1)),
                nomatch = 1L)
  list(sets = unname(args), designs = designs,
       group = args[[from]]$by_scenario$group)
}
