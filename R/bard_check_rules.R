#' Check the Rules of the OBD Selection of BARD and Tabulate Its Posterior
#' Probabilities
#'
#' @description
#'   Internal helper of \code{\link{sim_bard}} and
#'   \code{\link{bard_select_obd}}.
#'
#' @param margin,utility,tox_upper,resp_lower,cutoff_tox,cutoff_resp
#'   See \code{\link{bard_select_obd}}.
#' @param prior_tox,prior_resp
#'   See \code{\link{bard_select_obd}}.
#' @param max_n
#'   Largest number of patients at a dose. \code{NULL} for the checks only.
#'
#' @return
#'   A list of the rules for the compiled code. \code{prob_toxic} and
#'   \code{prob_futile} hold the posterior probabilities of an unacceptable
#'   DLT and response rate by number of patients and of events.
#'
#' @noRd
bard_check_rules <- function(margin, utility, tox_upper, resp_lower,
                             cutoff_tox, cutoff_resp, prior_tox, prior_resp,
                             max_n = NULL) {
  if (!is.numeric(margin) || length(margin) != 1L || !is.finite(margin) ||
      margin < 0 || margin >= 1) {
    stop("'margin' must be a single number from 0 to below 1", call. = FALSE)
  }
  check_scalar_prob(cutoff_tox, "cutoff_tox")
  check_scalar_prob(cutoff_resp, "cutoff_resp")
  des <- uboin_check_design(tox_upper, resp_lower, NULL, NULL, NULL, utility,
                            cutoff_tox, cutoff_resp, prior_tox, prior_resp,
                            stage1 = FALSE)
  out <- list(
    margin = as.numeric(margin), utility = des$utility, prior_utility = 0.25,
    cutoff_eli = as.numeric(cutoff_tox),
    cutoff_eli_resp = as.numeric(cutoff_resp)
  )
  if (is.null(max_n)) return(out)

  prob_toxic <- matrix(0, max_n + 1L, max_n + 1L)
  prob_futile <- prob_toxic
  for (n in 0:max_n) {
    count <- 0:n
    prob_toxic[n + 1L, count + 1L] <- stats::pbeta(
      tox_upper, des$prior_tox[1L] + count, des$prior_tox[2L] + n - count,
      lower.tail = FALSE
    )
    prob_futile[n + 1L, count + 1L] <- stats::pbeta(
      resp_lower, des$prior_resp[1L] + count, des$prior_resp[2L] + n - count
    )
  }
  c(out, list(max_n = as.integer(max_n), prob_toxic = as.numeric(t(prob_toxic)),
              prob_futile = as.numeric(t(prob_futile))))
}
