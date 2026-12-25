#' Posterior Probability of an Acceptable Mean Toxicity Score
#'
#' @description
#'   Internal helper of \code{\link{gboin_et_decision_table}} and
#'   \code{\link{tite_boin_et_decision_table}}: the probability on which the
#'   exclusion of a dose for its toxicity rests, under a uniform prior.
#'
#' @param x
#'   Numeric vector. Total normalized score.
#'
#' @param n
#'   Numeric vector. Number of patients.
#'
#' @param p_eli
#'   Numeric scalar. Limit of the mean score.
#'
#' @return
#'   A numeric vector of probabilities that the mean score is below
#'   \code{p_eli}.
#'
#' @keywords internal
#' @noRd
gboin_et_tox_prob <- function(x, n, p_eli) {
  stats::pbeta(p_eli, 1 + x, 1 + (n - x))
}
