#' Maximum Numbers of Cohorts of the Subtrials of the Waterfall Design
#'
#' @description
#'   Internal helper of \code{\link{waterfall_simulate}} and
#'   \code{\link{waterfall_next}}: check the numbers given or fill in the
#'   defaults.
#'
#' @param n_cohort,cohort_size
#'   See \code{\link{waterfall_simulate}}.
#'
#' @param dims
#'   Integer vector of length two. Numbers of levels of the two drugs.
#'
#' @return
#'   An integer vector with one value per level of drug A.
#'
#' @keywords internal
#' @noRd
waterfall_n_cohort <- function(n_cohort, cohort_size, dims) {
  # One subtrial per level of drug A: the first holds the first column and
  # the last row, the others the columns 2 to K of one row.
  n_doses <- c(sum(dims) - 1L, rep(dims[2L] - 1L, dims[1L] - 1L))
  if (is.null(n_cohort)) {
    n_cohort <- ceiling(round(4 / cohort_size, 2) * n_doses)
  }
  if (!is.numeric(n_cohort) || length(n_cohort) != dims[1L] ||
      any(!is.finite(n_cohort)) || any(n_cohort != round(n_cohort)) ||
      any(n_cohort < 1)) {
    stop("'n_cohort' must hold one whole number of at least 1 per level of ",
         "drug A, the maximum number of cohorts of each subtrial",
         call. = FALSE)
  }
  as.integer(n_cohort)
}
