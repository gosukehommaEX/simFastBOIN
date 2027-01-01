#' Means of the Errors on the Probit Scale
#'
#' @description
#'   Internal helper of \code{\link{random_tox_scenarios}} with
#'   \code{method = "probit"}: the means \eqn{\mu_1} and \eqn{\mu_2} of Liu
#'   and Yuan (2015) with which the DLT probabilities of the doses next to the
#'   MTD differ from that of the MTD by \code{mean_step} on average.
#'
#' @param target,mean_step,sigma As in \code{\link{random_tox_scenarios}}.
#'
#' @return Numeric vector of length two.
#'
#' @noRd
random_probit_means <- function(target, mean_step, sigma) {
  # Expectations over normal errors as means over equally spaced quantiles
  z_target <- stats::qnorm(target)
  e0 <- stats::qnorm((seq_len(100L) - 0.5) / 100)
  e1 <- stats::qnorm((seq_len(500L) - 0.5) / 500)
  z <- z_target + sigma[1L] * e0
  p <- stats::pnorm(z)
  mirror <- stats::qnorm(2 * target - p)
  step <- function(mu, side) {
    shift <- (mu + sigma[2L] * e1)^2
    at <- if (side < 0) ifelse(z > z_target, mirror, z) else
      ifelse(z < z_target, mirror, z)
    next_p <- stats::pnorm(outer(at, side * shift, "+"))
    side * (mean(next_p) - mean(p))
  }
  vapply(c(-1, 1), function(side) {
    range <- c(step(0, side), step(4, side))
    if (mean_step <= range[1L] || mean_step >= range[2L]) {
      stop("'mean_step' must lie between ", signif(range[1L], 2L), " and ",
           signif(range[2L], 2L), " for this 'target' and 'sigma'",
           call. = FALSE)
    }
    stats::uniroot(function(mu) step(mu, side) - mean_step, c(0, 4),
                   tol = 1e-8)$root
  }, numeric(1))
}
