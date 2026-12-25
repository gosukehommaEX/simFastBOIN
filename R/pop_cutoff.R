#' Cutoffs of the PoP Design from a Loss Function
#'
#' @description
#'   Compute the two cutoffs of the predictive Bayes factor that the PoP
#'   design of Fu, Zhou and Lee (2025) uses, for the transition to another
#'   dose and for the exclusion of doses, from the losses of wrong decisions.
#'
#' @param b1
#'   Numeric scalar. Loss of a transition from a dose that is the MTD.
#'   Defaults to 0.2.
#'
#' @param b2
#'   Numeric scalar. Loss of a stay at a dose that is not the MTD. Defaults
#'   to 2 / 3.
#'
#' @param b3
#'   Numeric scalar. Loss of a transition without exclusion from a dose that
#'   is not the MTD. Defaults to 1 / 6.
#'
#' @return
#'   A named numeric vector with the elements
#'   \item{transition}{The cutoff \eqn{(b_2 - b_3) / b_1} below which the dose
#'     changes.}
#'   \item{exclusion}{The cutoff \eqn{b_3 / (1 - b_1)} below which doses are
#'     excluded.}
#'
#' @details
#'   There are three decisions at a dose: stay, change the dose, or change the
#'   dose and exclude the current one. If the current dose is the MTD, their
#'   losses are 0, \code{b1} and 1. If it is not, they are \code{b2},
#'   \code{b3} and 0. The cutoffs minimize the posterior expected loss when
#'   the two hypotheses have the same prior probability. The losses must
#'   satisfy \eqn{0 < b_2 < 1}, \eqn{0 < b_3 < b_2 / 2} and
#'   \eqn{0 < b_1 < b_2 (1 - b_3)}, as in the article.
#'
#'   The predictive Bayes factor is at most about \eqn{e = 2.718}, so a
#'   transition cutoff above \eqn{e} leaves no room for a stay. A warning is
#'   given in that case.
#'
#' @references
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#' @examples
#' # The cutoffs of the article, 2.5 and 5 / 24
#' pop_cutoff()
#'
#' # A larger loss for leaving the MTD makes the design stay more often
#' pop_cutoff(b1 = 0.3)
#'
#' @seealso \code{\link{pop_boundary}}, \code{\link{sim_pop}}
#'
#' @export
pop_cutoff <- function(b1 = 0.2, b2 = 2 / 3, b3 = 1 / 6) {

  check_scalar_prob(b1, "b1")
  check_scalar_prob(b2, "b2")
  check_scalar_prob(b3, "b3")
  if (b3 >= 0.5 * b2) {
    stop("'b3' must be below half of 'b2'", call. = FALSE)
  }
  if (b1 >= b2 * (1 - b3)) {
    stop("'b1' must be below b2 * (1 - b3)", call. = FALSE)
  }

  out <- c(transition = (b2 - b3) / b1, exclusion = b3 / (1 - b1))
  if (out[["transition"]] > exp(1)) {
    warning("the transition cutoff is above e = 2.718, so the dose changes ",
            "after almost every cohort", call. = FALSE)
  }
  out
}
