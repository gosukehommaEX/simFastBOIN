#' Check the Counts of the Combinations of a Trial
#'
#' @description
#'   Internal validation helper of the functions that give the dose combination
#'   of the next cohort from counts.
#'
#' @param counts
#'   Named list of matrices. The first one holds the numbers of patients, the
#'   others numbers among them.
#'
#' @return
#'   A list of integer matrices with the names of \code{counts}; an error when
#'   the check fails.
#'
#' @keywords internal
#' @noRd
next_dose_count_matrix <- function(counts) {
  for (nm in names(counts)) {
    x <- counts[[nm]]
    if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) || any(x < 0) ||
        any(x != round(x))) {
      stop("'", nm, "' must be a matrix of whole numbers, with one row per ",
           "level of drug A and one column per level of drug B",
           call. = FALSE)
    }
    if (!identical(dim(x), dim(counts[[1L]]))) {
      stop("'", nm, "' must have the dimensions of '", names(counts)[1L], "'",
           call. = FALSE)
    }
    if (any(x > counts[[1L]])) {
      stop("'", nm, "' must not exceed '", names(counts)[1L],
           "' at any combination", call. = FALSE)
    }
    counts[[nm]] <- matrix(as.integer(x), nrow(x), ncol(x))
  }
  counts
}
