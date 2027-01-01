#' Standard Errors of Averages over Random Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}} and
#'   \code{\link{oc_difference}}. When the numbers of scenarios per position of
#'   the correct dose are fixed, the variation between the positions does not
#'   count, as in a stratified sample.
#'
#' @param x Numeric matrix with one row per scenario.
#' @param strata \code{NULL}, for scenarios drawn independently, or a vector
#'   with the position of every scenario.
#'
#' @return Numeric vector with one standard error per column of \code{x}.
#'
#' @noRd
random_std_error <- function(x, strata = NULL) {
  n <- colSums(!is.na(x))
  if (!is.null(strata)) {
    size <- as.vector(rowsum(rep(1, nrow(x)), strata))
    if (min(size) < 2) strata <- NULL
  }
  if (is.null(strata)) {
    return(unname(apply(x, 2L, stats::sd, na.rm = TRUE) / sqrt(n)))
  }
  # Scenarios with fixed positions have no missing quantities, except for
  # those that the design does not have at all.
  x <- sweep(x, 2L, colMeans(x))
  within <- (rowsum(x^2, strata) - rowsum(x, strata)^2 / size) / (size - 1)
  unname(sqrt(pmax(colSums(size * within), 0)) / nrow(x))
}
