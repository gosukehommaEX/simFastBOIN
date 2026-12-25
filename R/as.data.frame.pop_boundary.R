#' Convert PoP Decision Boundaries to a Data Frame
#'
#' @description
#'   Return the decision boundaries of \code{\link{pop_boundary}} as a data
#'   frame with one row for each number of patients.
#'
#' @param x
#'   An object of class \code{pop_boundary}.
#'
#' @param row.names,optional,...
#'   Arguments of the generic function, currently ignored.
#'
#' @return
#'   A data frame with the columns \code{n_pts}, \code{escalate_if_dlt_leq},
#'   \code{deescalate_if_dlt_geq}, \code{exclude_below_if_dlt_leq} and
#'   \code{exclude_above_if_dlt_geq}.
#'
#' @examples
#' as.data.frame(pop_boundary(target = 0.25, max_n = 6))
#'
#' @seealso \code{\link{pop_boundary}}
#'
#' @export
as.data.frame.pop_boundary <- function(x, row.names = NULL, optional = FALSE,
                                       ...) {
  data.frame(
    n_pts = x$n,
    escalate_if_dlt_leq = x$b_esc,
    deescalate_if_dlt_geq = x$b_deesc,
    exclude_below_if_dlt_leq = x$b_low,
    exclude_above_if_dlt_geq = x$b_elim,
    stringsAsFactors = FALSE
  )
}
