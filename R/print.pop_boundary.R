#' Print PoP Decision Boundaries
#'
#' @description
#'   Display the decision boundaries produced by \code{\link{pop_boundary}}.
#'
#' @param x
#'   An object of class \code{pop_boundary}.
#'
#' @param cohort_size
#'   Integer scalar or \code{NULL}. When supplied, only the sample sizes that
#'   are multiples of \code{cohort_size} are shown.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @examples
#' print(pop_boundary(target = 0.25, max_n = 30), cohort_size = 3)
#'
#' @seealso \code{\link{pop_boundary}}
#'
#' @export
print.pop_boundary <- function(x, cohort_size = NULL, ...) {

  # Validate before printing anything, so that a rejected argument does not
  # leave a half-written table behind.
  keep <- seq_along(x$n)
  if (!is.null(cohort_size)) {
    check_count(cohort_size, "cohort_size", 1L)
    keep <- keep[x$n %% as.integer(cohort_size) == 0L]
  }

  cat("PoP decision boundaries\n")
  cat("  target DLT rate   : ", format(x$target), "\n", sep = "")
  cat("  cutoff transition : ", format(x$cutoff_transition), "\n", sep = "")
  cat("  cutoff exclusion  : ", format(round(x$cutoff_exclusion, 4)), "\n",
      sep = "")
  cat("\n")

  if (length(keep) == 0L) {
    cat("No sample size in the table is a multiple of the cohort size.\n")
    return(invisible(x))
  }

  tab <- rbind(
    "Number of patients treated" = x$n[keep],
    "Escalate if # of DLT <=" = x$b_esc[keep],
    "De-escalate if # of DLT >=" = x$b_deesc[keep],
    "Exclude this dose and below if # of DLT <=" = x$b_low[keep],
    "Exclude this dose and above if # of DLT >=" = x$b_elim[keep]
  )
  colnames(tab) <- rep("", ncol(tab))
  print(tab, na.print = "NA", quote = FALSE)

  invisible(x)
}
