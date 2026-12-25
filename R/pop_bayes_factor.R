#' Predictive Bayes Factor of the PoP Design
#'
#' @description
#'   The factor PrBF of Fu, Zhou and Lee (2025) in favor of the hypothesis
#'   that the DLT probability of a dose is the target. Internal.
#'
#' @param n_tox
#'   Numeric vector. Number of patients with a DLT.
#'
#' @param n_pts
#'   Numeric scalar or vector. Number of patients treated.
#'
#' @param target
#'   Numeric scalar. Target DLT probability.
#'
#' @return
#'   A numeric vector.
#'
#' @details
#'   The prior under the alternative is uniform, so that the predictive
#'   probability of a DLT is \eqn{(y + 1) / (n + 2)}.
#'
#' @keywords internal
#' @noRd
pop_bayes_factor <- function(n_tox, n_pts, target) {
  p_pred <- (n_tox + 1) / (n_pts + 2)
  exp(1 + n_tox * log(target / p_pred) +
        (n_pts - n_tox) * log((1 - target) / (1 - p_pred)))
}
