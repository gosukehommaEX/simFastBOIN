#' Contribution of Every Scenario to the Averages over Scenarios
#'
#' @description
#'   Internal helper of the functions for results over random scenarios. The
#'   averages of the columns are the quantities of \code{\link{oc_compare}}.
#'   The percentages of the patients are ratios of two averages; their
#'   contributions are the linear approximation of the delta method, as in
#'   \code{oc_contributions()}.
#'
#' @param by Data frame, rows of \code{by_scenario} of a \code{random_oc}
#'   object.
#'
#' @return Numeric matrix with one row per scenario and one column per
#'   quantity.
#'
#' @noRd
random_contributions <- function(by) {
  out <- as.matrix(by[names(oc_metric_labels())])
  total <- by$total_n_pts
  for (what in c("correct", "overdose")) {
    n <- by[[paste0("n_pts_", what)]]
    ratio <- mean(n) / mean(total)
    out[, paste0("pct_patients_", what)] <-
      100 * (ratio + (n - ratio * total) / mean(total))
  }
  rownames(out) <- NULL
  out
}
