#' Exact Quantities of the 3+3 Design for Every Scenario
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}, with
#'   \code{\link{oc_3p3}} for each scenario.
#'
#' @param cells Result of \code{random_truth_cells()}.
#' @param args List of arguments of \code{\link{oc_3p3}}.
#'
#' @return Data frame as from \code{random_by_scenario()}.
#'
#' @noRd
random_oc_3p3 <- function(cells, args) {
  n_scenarios <- nrow(cells$p_true)
  sel <- n_pts <- matrix(0, n_scenarios, ncol(cells$p_true))
  none <- numeric(n_scenarios)
  for (s in seq_len(n_scenarios)) {
    x <- do.call(oc_3p3, c(list(p_true = cells$p_true[s, ]), args))
    sel[s, ] <- x$sel_percent
    n_pts[s, ] <- x$n_pts_dose
    none[s] <- x$percent_no_mtd
  }
  n_correct <- rowSums(n_pts * cells$correct)
  n_over <- rowSums(n_pts * cells$over)
  total <- rowSums(n_pts)
  data.frame(
    pct_correct = ifelse(rowSums(cells$correct) > 0,
                         rowSums(sel * cells$correct), NA_real_),
    n_pts_correct = n_correct, pct_patients_correct = 100 * n_correct / total,
    pct_overdose_selected = rowSums(sel * cells$over),
    n_pts_overdose = n_over, pct_patients_overdose = 100 * n_over / total,
    pct_no_selection = none, total_n_pts = total, duration = NA_real_
  )
}
