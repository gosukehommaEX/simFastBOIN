#' True Doses and Overdoses of a Scenario
#'
#' @description
#'   Internal helper of \code{\link{oc_compare}} and
#'   \code{\link{oc_difference}}. Find the scenario of a design result in
#'   \code{truth}, check that the DLT probabilities agree, and mark the
#'   correct doses and the overdoses.
#'
#' @param set One element of the result of \code{oc_collect()}.
#' @param s Character scalar, the name of the scenario.
#' @param truth The result of \code{\link{oc_scenarios}}.
#' @param overdose_cutoff Numeric scalar, see \code{\link{oc_compare}}.
#'
#' @return A list with the logical vectors \code{correct} and \code{over},
#'   with one element per dose.
#'
#' @noRd
oc_truth_cells <- function(set, s, truth, overdose_cutoff) {
  if (!s %in% levels(truth$scenario)) {
    stop("scenario '", s, "' of design '", set$design, "' is not in ",
         "'truth'", call. = FALSE)
  }
  tr <- truth[truth$scenario == s, , drop = FALSE]
  p_true <- as.vector(set$scenarios[[s]]$p_true)
  if (length(p_true) != nrow(tr) || any(abs(p_true - tr$p_true) > 1e-10)) {
    stop("the DLT probabilities of scenario '", s, "' differ between ",
         "design '", set$design, "' and 'truth'", call. = FALSE)
  }
  list(
    correct = if (set$target_type == "MTD") tr$true_mtd else tr$true_obd,
    over = tr$p_true - overdose_cutoff > 1e-12
  )
}
