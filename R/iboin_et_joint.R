#' Integer Boundaries of the J-iBOIN-ET Design
#'
#' @description
#'   Internal helper. For one dose and one number of patients, find the
#'   integers \code{a}, \code{b} and \code{c} of Section 2.2.2 of Zhao, Liu
#'   and Takeda (2023) that minimize the joint probability of an incorrect
#'   decision (Appendix A.1 of the article).
#'
#' @param n Number of patients treated at the dose.
#' @param prior Matrix of the prior probabilities of the six hypotheses at
#'   the dose, as in the \code{prob} component of \code{iboin_et_prior()}.
#' @param par Design parameters, from \code{boin_et_check_design()}.
#' @param side Negative when the dose is below the prior OBD, zero at the
#'   prior OBD and positive above it.
#'
#' @return Named numeric vector: the integer boundaries \code{esc} (= a),
#'   \code{deesc} (= b + 2) and \code{resp} (= c), and the boundaries
#'   \code{lambda1}, \code{lambda2} and \code{eta1} of the rates.
#'
#' @importFrom stats pbinom
#'
#' @noRd
iboin_et_joint <- function(n, prior, par, side) {
  eps <- 1e-10
  tox <- c(par$p_saf, par$target, par$p_tox)
  resp <- c(par$p_saf_resp, par$target_resp)

  # The integers for which the open intervals (1) to (3) of the article are
  # not empty.
  k <- -1L:n
  low1 <- pmax(k / n, tox[1L])
  upp1 <- pmin((k + 1) / n, tox[2L])
  low2 <- pmax((k + 1) / n, tox[2L])
  upp2 <- pmin((k + 2) / n, tox[3L])
  low3 <- pmax(k / n, resp[1L])
  upp3 <- pmin((k + 1) / n, resp[2L])
  a <- k[low1 < upp1 - eps & k >= 0L]
  b <- k[low2 < upp2 - eps]
  x <- k[low3 < upp3 - eps & k >= 0L]

  # Triples with the same probability are ordered as the article orders the
  # boundaries: the widest escalation and the narrowest de-escalation region
  # below the prior OBD, the reverse above it, and the widest stay region at
  # the prior OBD.
  if (side < 0) {
    a <- rev(a)
    b <- rev(b)
    x <- rev(x)
  } else if (side == 0) {
    b <- rev(b)
  }
  grid <- expand.grid(a = a, b = b, x = x)

  err <- 0
  for (i in 1:3) {
    for (m in 1:2) {
      pa <- pbinom(grid$a, n, tox[i])
      pb <- pbinom(grid$b, n, tox[i])
      px <- pbinom(grid$x, n, resp[m])
      # Two of the three decisions of the middle region are incorrect.
      middle <- 2 / 3 * px * (pb - pa)
      wrong <- if (i == 1L && m == 1L) {
        pb * (1 - px) + middle + (1 - pb)
      } else if (i == 2L && m == 1L) {
        0
      } else if (i < 3L) {
        pa * px + middle + (1 - pb)
      } else {
        pa * px + middle + pb * (1 - px)
      }
      err <- err + prior[i, m] * wrong
    }
  }
  best <- which(err <= min(err) + 1e-12)[1L]
  at_a <- match(grid$a[best], k)
  at_b <- match(grid$b[best], k)
  at_x <- match(grid$x[best], k)

  c(
    esc = grid$a[best],
    deesc = grid$b[best] + 2,
    resp = grid$x[best],
    lambda1 = if (side < 0) upp1[at_a] else low1[at_a],
    lambda2 = if (side > 0) low2[at_b] else upp2[at_b],
    eta1 = if (side < 0) upp3[at_x] else low3[at_x]
  )
}
