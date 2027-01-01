#' Quantities of Every Scenario
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. Average the
#'   quantities of \code{\link{oc_compare}} over the trials of each scenario.
#'
#' @param found Result of \code{oc_trial_cells()} for consecutive trials of the
#'   scenarios. For the waterfall design \code{selected} is a matrix with one
#'   column per level of drug A.
#' @param correct,over Logical matrices with one row per scenario and one
#'   column per dose.
#'
#' @return Data frame with one row per scenario and the columns named as
#'   \code{oc_metric_labels()}.
#'
#' @noRd
random_by_scenario <- function(found, correct, over) {
  n_scenarios <- nrow(correct)
  n_all <- nrow(found$n_pts)
  per_scenario <- function(x) {
    colMeans(matrix(as.numeric(x), ncol = n_scenarios))
  }
  row <- rep(seq_len(n_scenarios), each = n_all %/% n_scenarios)
  at <- function(k) {
    per_scenario(rowSums(found$n_pts * k[row, , drop = FALSE]))
  }

  selected <- found$selected
  if (is.matrix(selected)) {
    # Waterfall: the levels of drug B, one per level of drug A. The result is
    # correct when all of them agree with the true contour.
    dims <- c(ncol(selected), ncol(correct) %/% ncol(selected))
    chosen <- matrix(FALSE, n_all, ncol(correct))
    for (a in seq_len(dims[1L])) {
      some <- which(!is.na(selected[, a]))
      chosen[cbind(some, a + dims[1L] * (selected[some, a] - 1L))] <- TRUE
    }
    hit <- rowSums(chosen != found$contour[row, , drop = FALSE]) == 0
    overdose <- rowSums(chosen & over[row, , drop = FALSE]) > 0
    none <- rowSums(chosen) == 0
    any_correct <- rowSums(found$contour) > 0
  } else {
    none <- is.na(selected)
    cell <- cbind(row, selected)[!none, , drop = FALSE]
    hit <- overdose <- logical(n_all)
    hit[!none] <- correct[cell]
    overdose[!none] <- over[cell]
    any_correct <- rowSums(correct) > 0
  }

  n_correct <- at(correct)
  n_over <- at(over)
  total <- per_scenario(rowSums(found$n_pts))
  out <- data.frame(
    pct_correct = ifelse(any_correct, 100 * per_scenario(hit), NA_real_),
    n_pts_correct = n_correct,
    pct_patients_correct = 100 * n_correct / total,
    pct_overdose_selected = 100 * per_scenario(overdose),
    n_pts_overdose = n_over,
    pct_patients_overdose = 100 * n_over / total,
    pct_no_selection = 100 * per_scenario(none),
    total_n_pts = total,
    duration = if (is.null(found$duration)) NA_real_ else
      per_scenario(found$duration)
  )
  out
}
