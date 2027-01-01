#' Random Dose-Toxicity and Dose-Response Scenarios
#'
#' @description
#'   Generate many scenarios with DLT and response probabilities at random,
#'   with the algorithm of Takeda and colleagues (2025), to compare designs that
#'   select an optimal biological dose (OBD). The result goes to
#'   \code{\link{sim_random_scenarios}}.
#'
#' @param n_scenarios,n_doses,balanced,seed
#'   As in \code{\link{random_tox_scenarios}}; \code{balanced} refers to the
#'   level of the OBD.
#'
#' @param target
#'   Numeric scalar. Target DLT probability. The MTD is the dose whose DLT
#'   probability is closest to it.
#'
#' @param target_resp
#'   Numeric scalar. Minimum acceptable response probability, which gives the
#'   default of \code{resp_limit}. It is not used when \code{resp_limit} is
#'   given.
#'
#' @param obd
#'   Integer vector. The dose levels at which the OBD can lie. Defaults to
#'   \code{NULL}, all doses.
#'
#' @param tox_limit
#'   Numeric scalar or \code{NULL}. The DLT probability of the OBD is below
#'   this limit. Defaults to \code{NULL}, the upper boundary of the DLT rate of
#'   \code{\link{sim_bf_boin_et}}, 0.359 for a target of 0.30.
#'
#' @param resp_limit
#'   Numeric scalar or \code{NULL}. The response probability of the OBD is
#'   above this limit plus 0.05. Defaults to \code{NULL}, the boundary of the
#'   response rate of \code{\link{sim_bf_boin_et}}, 0.197 for
#'   \code{target_resp = 0.25}.
#'
#' @param psi00,psi11
#'   Numeric scalars. Utilities of a patient with neither a DLT nor a response
#'   and with both, on the scale where a response without a DLT scores 100 and
#'   a DLT without a response scores 0. Default to 40 and 60.
#'
#' @param plateau
#'   Numeric scalar. Probability of drawing response probabilities that stay
#'   constant above the OBD. Otherwise they increase up to a dose that is drawn
#'   from the OBD and the higher doses, and decrease after it. Defaults to 0.5,
#'   the value of the article. Drawn scenarios that do not meet the conditions
#'   in the details are dropped, more often those of the second kind, so that
#'   the share of constant ones among the scenarios returned is larger, about
#'   two thirds with the default settings.
#'
#' @return
#'   An object of class \code{random_scenarios} as in
#'   \code{\link{random_tox_scenarios}}, with the matrix \code{p_resp} of
#'   response probabilities and the levels \code{obd} of the OBD in addition.
#'
#' @details
#'   A scenario with \eqn{J} doses and the OBD at level \eqn{k} is made in these
#'   steps, with the target \eqn{\phi}{phi} (Section 3.3 of the article):
#'   \enumerate{
#'     \item Draw the level of the MTD from \eqn{k}, ..., \eqn{J} with equal
#'       probabilities.
#'     \item Set the upper bound of the DLT probabilities. When \eqn{m} doses
#'       lie above the MTD, it is the largest of \eqn{m} uniform variates on
#'       (\eqn{\phi}{phi}, 1), but at least \eqn{\phi + 0.1}{phi + 0.1}. When
#'       the MTD is the highest dose, it is \eqn{\phi + (1 - \phi) Q}{phi +
#'       (1 - phi) Q} with \eqn{Q} from a Beta(0.5, 1) distribution.
#'     \item Draw sorted uniform DLT probabilities below the bound until the
#'       MTD is at the level of step 1.
#'     \item Draw the upper bound of the response probabilities from the uniform
#'       distribution on (\code{resp_limit} + 0.1, 1) and the response
#'       probabilities below it, with or without a plateau.
#'     \item Keep the scenario if the OBD has a higher utility than every other
#'       dose, a DLT probability below \code{tox_limit} and a response
#'       probability above \code{resp_limit} + 0.05. Otherwise start again with
#'       step 1.
#'   }
#'   The utility is that of \code{\link{oc_scenarios}} for independent outcomes
#'   (\code{resp_cor = 0}). Takeda and colleagues (2025) used the same number
#'   of scenarios for every level of the OBD.
#'
#' @references
#'   Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
#'   Bayesian optimal interval design using efficacy and toxicity outcomes for
#'   dose optimization. Pharmaceutical Statistics, 24, e2470.
#'   \doi{10.1002/pst.2470}
#'
#' @seealso \code{\link{sim_random_scenarios}},
#'   \code{\link{random_tox_scenarios}}, \code{\link{plot.random_scenarios}}
#'
#' @examples
#' scenarios <- random_tox_resp_scenarios(n_scenarios = 1000, n_doses = 5,
#'                                        target = 0.30, target_resp = 0.25)
#' scenarios
#'
#' @export
random_tox_resp_scenarios <- function(n_scenarios, n_doses, target,
                                      target_resp = NULL, obd = NULL,
                                      balanced = TRUE, tox_limit = NULL,
                                      resp_limit = NULL, psi00 = 40,
                                      psi11 = 60, plateau = 0.5,
                                      seed = 123) {

  call_expr <- match.call()
  check_count(n_scenarios, "n_scenarios", 1L)
  check_count(n_doses, "n_doses", 2L)
  check_scalar_prob(target, "target", upper = 0.9)
  check_flag(balanced, "balanced")
  if (is.null(tox_limit)) tox_limit <- boin_lambda(target)$lambda_d
  if (is.null(resp_limit)) {
    if (is.null(target_resp)) {
      stop("give 'target_resp' or 'resp_limit'", call. = FALSE)
    }
    check_scalar_prob(target_resp, "target_resp")
    resp_limit <- boin_lambda(target_resp)$lambda_e
  }
  check_scalar_prob(tox_limit, "tox_limit")
  check_scalar_prob(resp_limit, "resp_limit", upper = 0.9)
  for (nm in c("psi00", "psi11")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0 ||
        v > 100) {
      stop("'", nm, "' must be a single number between 0 and 100",
           call. = FALSE)
    }
  }
  if (!is.numeric(plateau) || length(plateau) != 1L ||
      !is.finite(plateau) || plateau < 0 || plateau > 1) {
    stop("'plateau' must be a single number from 0 to 1", call. = FALSE)
  }

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(random_seeds(seed, 1L))
  }
  at <- random_positions(n_scenarios, n_doses, obd, balanced, "obd")
  res <- random_tox_resp_cpp(at, as.integer(n_doses), target, tox_limit,
                             resp_limit, psi00, psi11, plateau,
                             max_draws = 1e6)
  settings <- list(method = "tox_resp", target = target,
                   balanced = balanced, target_resp = target_resp,
                   tox_limit = tox_limit, resp_limit = resp_limit,
                   psi00 = psi00, psi11 = psi11, plateau = plateau,
                   seed = seed)
  new_random_scenarios(res$p_true, res$p_resp, res$mtd, at, settings,
                       call_expr)
}
