#' Posterior Probability of a Sufficient Mean Efficacy Score
#'
#' @description
#'   Internal helper of \code{\link{gboin_et_decision_table}} and
#'   \code{\link{tite_boin_et_decision_table}}: the probability on which the
#'   exclusion of a dose for its efficacy rests, under a uniform prior.
#'
#' @param x
#'   Numeric vector. Total normalized score.
#'
#' @param n
#'   Numeric vector. Number of patients.
#'
#' @param p_eli_resp
#'   Numeric scalar. Limit of the mean score.
#'
#' @return
#'   A numeric vector of probabilities that the mean score is above
#'   \code{p_eli_resp}.
#'
#' @keywords internal
#' @noRd
gboin_et_resp_prob <- function(x, n, p_eli_resp) {
  1 - stats::pbeta(p_eli_resp, 1 + x, 1 + (n - x))
}
