#' Prior Probabilities of the Six Hypotheses of the iBOIN-ET Design
#'
#' @description
#'   Internal helper. Check the skeletons and the prior effective sample
#'   sizes, find the prior OBD, apply the robust prior when requested, and
#'   turn them into the prior probabilities of the six point hypotheses at
#'   every dose, as in Section 2.2.1 of Zhao, Liu and Takeda (2023).
#'
#' @param par Design parameters, from \code{boin_et_check_design()}.
#' @param skeleton Prior DLT probability at each dose.
#' @param skeleton_resp Prior response probability at each dose.
#' @param prior_ess Prior effective sample size, one value or one per dose.
#' @param robust Whether to drop the prior information above the prior OBD
#'   when the prior OBD lies in the upper half of the doses.
#'
#' @return A list with the array \code{prob} of prior probabilities
#'   (toxicity hypotheses \code{p_saf}, \code{target} and \code{p_tox} by
#'   efficacy hypotheses \code{p_saf_resp} and \code{target_resp} by doses),
#'   the effective sample sizes used (\code{prior_ess}) and given
#'   (\code{prior_ess_input}), and the prior OBD (\code{prior_obd}).
#'
#' @noRd
iboin_et_prior <- function(par, skeleton, skeleton_resp, prior_ess,
                           robust = FALSE) {

  # The checks of the toxicity skeleton and of the effective sample sizes are
  # those of the iBOIN design.
  tox <- iboin_prior(par$target, skeleton, prior_ess, par$p_saf, par$p_tox)
  n_doses <- length(skeleton)
  if (!is.numeric(skeleton_resp) || length(skeleton_resp) != n_doses ||
      any(!is.finite(skeleton_resp)) || any(skeleton_resp <= 0) ||
      any(skeleton_resp >= 1)) {
    stop("'skeleton_resp' must hold one prior response probability strictly ",
         "between 0 and 1 for each dose of 'skeleton'", call. = FALSE)
  }
  check_flag(robust, "robust")

  # The prior OBD is found from the skeletons as the OBD is from the data:
  # the highest response probability up to the prior MTD, ties to the lowest.
  upto <- seq_len(tox$prior_mtd)
  prior_obd <- which.max(round(skeleton_resp[upto], 10))

  ess_input <- tox$prior_ess_input
  ess <- ess_input
  if (robust && prior_obd >= n_doses / 2 && prior_obd < n_doses) {
    ess[(prior_obd + 1L):n_doses] <- 0L
  }

  # Posterior probabilities of the point values of theta given x events among
  # m patients, averaged over the binomial distribution of x.
  averaged <- function(theta, m, p) {
    x <- 0:m
    lik <- outer(x, theta, function(x, p) p^x * (1 - p)^(m - x))
    colSums(lik / rowSums(lik) * dbinom(x, m, p))
  }

  prob <- array(
    NA_real_, c(3L, 2L, n_doses),
    dimnames = list(c("p_saf", "target", "p_tox"),
                    c("p_saf_resp", "target_resp"),
                    paste0("DL", seq_len(n_doses)))
  )
  for (j in seq_len(n_doses)) {
    prob[, , j] <- outer(
      averaged(c(par$p_saf, par$target, par$p_tox), ess[j], skeleton[j]),
      averaged(c(par$p_saf_resp, par$target_resp), ess[j], skeleton_resp[j])
    )
  }

  list(prob = prob, prior_ess = ess, prior_ess_input = ess_input,
       prior_obd = prior_obd)
}
