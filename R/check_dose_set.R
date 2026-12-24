#' Validate the Set of Dose Combinations in a Trial
#'
#' @description
#'   Check the \code{dose_set} argument of the drug-combination functions, which
#'   marks the combinations that belong to the trial. The set must hold the
#'   lowest combination and the starting combination, and every other
#'   combination of the set needs one of the set to de-escalate to, one level
#'   lower of one drug. Internal.
#'
#' @param dose_set
#'   \code{NULL}, for the full matrix, or the object to check.
#'
#' @param n_rows
#'   Integer scalar. Number of dose levels of drug A.
#'
#' @param n_cols
#'   Integer scalar. Number of dose levels of drug B.
#'
#' @param start_dose
#'   Integer vector of length two. The starting combination, already validated.
#'
#' @return
#'   A logical matrix with \code{n_rows} rows and \code{n_cols} columns.
#'
#' @keywords internal
#' @noRd
check_dose_set <- function(dose_set, n_rows, n_cols, start_dose = c(1, 1)) {
  if (is.null(dose_set)) return(matrix(TRUE, n_rows, n_cols))
  if (!is.matrix(dose_set) || !is.logical(dose_set) || anyNA(dose_set) ||
      nrow(dose_set) != n_rows || ncol(dose_set) != n_cols) {
    stop("'dose_set' must be a logical matrix without missing values, with ",
         "one row per level of drug A and one column per level of drug B",
         call. = FALSE)
  }
  dose_set <- matrix(as.vector(dose_set), n_rows, n_cols)
  if (sum(dose_set) < 2L) {
    stop("'dose_set' must hold at least two combinations", call. = FALSE)
  }
  if (!dose_set[1L, 1L]) {
    stop("'dose_set' must hold the lowest combination, level 1 of both drugs",
         call. = FALSE)
  }
  if (!dose_set[start_dose[1L], start_dose[2L]]) {
    stop("'dose_set' must hold the starting combination", call. = FALSE)
  }

  # A design that de-escalates needs somewhere to go: every combination above
  # the lowest one has a neighbor in the set, one level lower of one drug. By
  # induction the whole set is then connected to the lowest combination.
  below_a <- rbind(FALSE, dose_set[-n_rows, , drop = FALSE])
  below_b <- cbind(FALSE, dose_set[, -n_cols, drop = FALSE])
  isolated <- dose_set & !below_a & !below_b
  isolated[1L, 1L] <- FALSE
  if (any(isolated)) {
    where <- which(isolated, arr.ind = TRUE)[1L, ]
    stop("combination A", where[1L], "B", where[2L], " of 'dose_set' has no ",
         "combination of the set one level lower of drug A or of drug B, so ",
         "the trial could not de-escalate from it", call. = FALSE)
  }
  dose_set
}
