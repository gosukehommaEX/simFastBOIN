#' Names of the Quantities of a Comparison
#'
#' @description
#'   Internal helper of the methods for \code{\link{oc_compare}} and
#'   \code{\link{oc_difference}}.
#'
#' @return A named character vector, one label per column of the result of
#'   \code{oc_compare()} that judges a design.
#'
#' @noRd
oc_metric_labels <- function() {
  c(pct_correct = "Correct selection (%)",
    n_pts_correct = "Patients at the correct dose",
    pct_patients_correct = "Patients at the correct dose (%)",
    pct_overdose_selected = "Overdose selected (%)",
    n_pts_overdose = "Patients at overdoses",
    pct_patients_overdose = "Patients at overdoses (%)",
    pct_no_selection = "No selection (%)",
    total_n_pts = "Patients", duration = "Duration")
}
