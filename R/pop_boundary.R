#' Decision Boundaries of the PoP Design
#'
#' @description
#'   Compute the numbers of DLTs that lead to dose escalation, to dose
#'   de-escalation and to the exclusion of doses in the posterior predictive
#'   (PoP) design of Fu, Zhou and Lee (2025), for every number of patients
#'   treated at the current dose.
#'
#' @param target
#'   Numeric scalar. Target DLT probability, for example 0.25.
#'
#' @param max_n
#'   Integer scalar. Largest number of patients treated at a single dose.
#'
#' @param cutoff_transition
#'   Numeric scalar. The dose changes when the predictive Bayes factor falls
#'   below this value. Defaults to 2.5, the value of the article. See
#'   \code{\link{pop_cutoff}}.
#'
#' @param cutoff_exclusion
#'   Numeric scalar. Doses are excluded when the predictive Bayes factor falls
#'   below this value. Defaults to 5 / 24, the value of the article. With 0 no
#'   dose is excluded.
#'
#' @return
#'   An object of class \code{pop_boundary}, which is a list with components
#'   \item{n}{Numbers of patients, from 1 to \code{max_n}.}
#'   \item{b_esc}{Escalate when the number of DLTs is at most this value.}
#'   \item{b_deesc}{De-escalate when the number of DLTs is at least this
#'     value.}
#'   \item{b_low}{Exclude the current dose and all lower doses as
#'     subtherapeutic when the number of DLTs is at most this value.}
#'   \item{b_elim}{Exclude the current dose and all higher doses as too toxic
#'     when the number of DLTs is at least this value.}
#'   \item{target, cutoff_transition, cutoff_exclusion}{The inputs.}
#'   A boundary is \code{NA} where no number of DLTs leads to the decision.
#'
#' @details
#'   With \eqn{y} DLTs among \eqn{n} patients the predictive Bayes factor is
#'   \deqn{e \left\{\frac{\phi (n + 2)}{y + 1}\right\}^{y}
#'     \left\{\frac{(1 - \phi) (n + 2)}{n - y + 1}\right\}^{n - y},}
#'   where \eqn{\phi} is the target. It is close to \eqn{e} when the DLT rate
#'   is close to the target and falls toward 0 as the rate moves away from
#'   it. Below \code{cutoff_transition} the dose is raised if \eqn{y < \phi n}
#'   and lowered if \eqn{y > \phi n}. Below \code{cutoff_exclusion} the
#'   current dose is also excluded, with all lower doses in the first case and
#'   with all higher doses in the second.
#'
#'   Unlike the boundaries of \code{\link{boin_boundary}}, those of the PoP
#'   design are not a fixed interval for the DLT rate: the interval becomes
#'   narrower as patients are treated at the dose.
#'
#' @references
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#' @examples
#' # Table 1 of Fu, Zhou and Lee (2025)
#' bound <- pop_boundary(target = 0.25, max_n = 30)
#' print(bound, cohort_size = 3)
#'
#' as.data.frame(bound)[1:6, ]
#'
#' @seealso \code{\link{pop_cutoff}}, \code{\link{pop_decision_table}},
#'   \code{\link{sim_pop}}
#'
#' @export
pop_boundary <- function(target, max_n, cutoff_transition = 2.5,
                         cutoff_exclusion = 5 / 24) {

  check_scalar_prob(target, "target")
  check_count(max_n, "max_n", 1L)
  pop_check_cutoffs(cutoff_transition, cutoff_exclusion)
  max_n <- as.integer(max_n)

  limits <- vapply(seq_len(max_n), function(n) {
    y <- 0:n
    factor <- pop_bayes_factor(y, n, target)
    below <- y < target * n - 1e-9
    above <- y > target * n + 1e-9
    change <- factor < cutoff_transition
    exclude <- factor < cutoff_exclusion
    highest <- function(hit) if (any(hit)) max(y[hit]) else NA_integer_
    lowest <- function(hit) if (any(hit)) min(y[hit]) else NA_integer_
    c(highest(change & below), lowest(change & above),
      highest(exclude & below), lowest(exclude & above))
  }, integer(4L))

  structure(
    list(
      n = seq_len(max_n),
      b_esc = limits[1L, ],
      b_deesc = limits[2L, ],
      b_low = limits[3L, ],
      b_elim = limits[4L, ],
      target = target,
      cutoff_transition = cutoff_transition,
      cutoff_exclusion = cutoff_exclusion
    ),
    class = "pop_boundary"
  )
}
