#' Contribution of Every Trial to the Quantities of a Comparison
#'
#' @description
#'   Internal helper of \code{\link{oc_difference}}. Write every quantity of
#'   \code{\link{oc_compare}} as an average over the trials.
#'
#' @param set One element of the result of \code{oc_collect()}.
#' @param s Character scalar, the name of the scenario.
#' @param cells The result of \code{oc_truth_cells()}.
#'
#' @return A list with \code{value}, the quantities, and \code{trial}, a matrix
#'   with one row per trial and one column per quantity, or \code{NULL} when
#'   the operating characteristics are exact. The averages of the columns are
#'   the quantities.
#'
#' @details
#'   The percentage of the patients is a ratio of two averages, A / B. The
#'   contribution of trial i is its linear approximation
#'   \eqn{A / B + (a_i - b_i A / B) / B}, so that the standard error is the one
#'   of the delta method.
#'
#' @noRd
oc_contributions <- function(set, s, cells) {
  x <- set$results[[s]]
  metrics <- names(oc_metric_labels())

  if (inherits(x, "oc_3p3") && identical(x$method, "exact")) {
    z <- set$scenarios[[s]]
    n_pts <- z$n_pts
    pct_pts <- function(k) 100 * sum(n_pts[k]) / sum(n_pts)
    value <- c(
      if (any(cells$correct)) sum(z$sel[cells$correct]) else NA_real_,
      sum(n_pts[cells$correct]), pct_pts(cells$correct),
      sum(z$sel[cells$over]),
      sum(n_pts[cells$over]), pct_pts(cells$over), z$no_sel, sum(n_pts),
      NA_real_
    )
    return(list(value = stats::setNames(value, metrics), trial = NULL))
  }

  found <- oc_trial_cells(x, set$design)
  n_trials <- length(found$selected)
  none <- is.na(found$selected)
  hit <- function(k) {
    out <- logical(n_trials)
    out[!none] <- k[found$selected[!none]]
    100 * out
  }
  at <- function(k) rowSums(found$n_pts[, k, drop = FALSE])
  all_pts <- rowSums(found$n_pts)
  share <- function(a) {
    ratio <- mean(a) / mean(all_pts)
    100 * (ratio + (a - ratio * all_pts) / mean(all_pts))
  }
  n_correct <- at(cells$correct)
  n_over <- at(cells$over)

  trial <- cbind(
    if (any(cells$correct)) hit(cells$correct) else rep(NA_real_, n_trials),
    n_correct, share(n_correct), hit(cells$over), n_over, share(n_over),
    100 * none, all_pts,
    if (is.null(found$duration)) rep(NA_real_, n_trials) else found$duration
  )
  colnames(trial) <- metrics
  list(value = colMeans(trial), trial = trial)
}
