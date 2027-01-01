#' Cumulative Category Probabilities for All Scenarios
#'
#' @description
#'   Internal helper of the designs with toxicity or efficacy grades.
#'
#' @param p_grade
#'   Numeric matrix with one row per category and one column per dose.
#'
#' @return
#'   Numeric matrix with one row per scenario. Its columns hold, dose by dose,
#'   the probabilities of each category or a higher one.
#'
#' @noRd
scenario_cum_rows <- function(p_grade) {
  n_cat <- nrow(p_grade)
  out <- scenario_rows(p_grade)
  first <- n_cat * (seq_len(ncol(p_grade)) - 1L)
  for (k in rev(seq_len(n_cat - 1L))) {
    out[, first + k] <- out[, first + k] + out[, first + k + 1L]
  }
  out
}
