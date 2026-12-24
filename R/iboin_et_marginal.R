#' Boundaries of the M-iBOIN-ET Design
#'
#' @description
#'   Internal helper. For one dose and one number of patients, evaluate the
#'   closed forms of Section 2.2.3 of Zhao, Liu and Takeda (2023), which
#'   minimize the probabilities of an incorrect decision for toxicity and for
#'   efficacy separately, and turn them into integer boundaries.
#'
#' @inheritParams iboin_et_joint
#'
#' @return Named numeric vector: the integer boundaries \code{esc},
#'   \code{deesc} and \code{resp}, the boundaries \code{lambda1},
#'   \code{lambda2} and \code{eta1} of the rates, and \code{searched}, 1 when
#'   the closed form put \code{lambda1} above \code{lambda2} and the integer
#'   boundaries were found by search.
#'
#' @noRd
iboin_et_marginal <- function(n, prior, par) {
  phi <- par$target
  phi1 <- par$p_saf
  phi2 <- par$p_tox
  delta <- par$target_resp
  delta1 <- par$p_saf_resp
  tox <- unname(rowSums(prior))
  resp <- unname(colSums(prior))

  lambda1 <- (log((1 - phi1) / (1 - phi)) + log(tox[1L] / tox[2L]) / n) /
    log(phi * (1 - phi1) / (phi1 * (1 - phi)))
  lambda2 <- (log((1 - phi) / (1 - phi2)) + log(tox[2L] / tox[3L]) / n) /
    log(phi2 * (1 - phi) / (phi * (1 - phi2)))
  eta1 <- (log((1 - delta1) / (1 - delta)) + log(resp[1L] / resp[2L]) / n) /
    log(delta * (1 - delta1) / (delta1 * (1 - delta)))

  eps <- 1e-10
  esc <- floor(n * lambda1 + eps)
  deesc <- ceiling(n * lambda2 - eps)
  searched <- lambda1 > lambda2
  if (searched) {
    found <- iboin_search(n, tox[c(2L, 1L, 3L)], phi, phi1, phi2)
    esc <- found[1L]
    deesc <- found[2L]
  }

  # An observed rate of zero is never above a boundary: without a DLT the
  # rule does not de-escalate, and a negative boundary acts as zero, as in
  # Table 2 (C2) of the article.
  esc <- min(max(esc, 0), n)
  deesc <- min(max(deesc, esc + 1), n + 1)
  c(esc = esc, deesc = deesc,
    resp = min(max(floor(n * eta1 + eps), 0), n),
    lambda1 = lambda1, lambda2 = lambda2, eta1 = eta1,
    searched = as.numeric(searched))
}
