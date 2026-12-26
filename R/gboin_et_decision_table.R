#' Decision Table of the gBOIN-ET Design
#'
#' @description
#'   Tabulate the decision rule of the gBOIN-ET design of Takeda, Morita and
#'   Taguri (2022): the total toxicity and efficacy scores of the patients at
#'   the current dose at which the decision changes, for every number of
#'   patients. Such a table can be put into a protocol, so that the decision of
#'   every cohort can be looked up during the trial.
#'
#' @inheritParams gboin_et_simulate
#' @inheritParams gboin_et_next
#' @inheritParams gboin_boundary
#'
#' @return
#'   An object of class \code{gboin_et_decision_table}, which is a data frame
#'   with one row per number of patients and the columns
#'   \item{n}{Number of patients at the dose, 1 to \code{max_n}.}
#'   \item{tox_low}{The toxicity is low when the total toxicity score is at
#'     most this value.}
#'   \item{tox_high}{The toxicity is high when the total toxicity score is at
#'     least this value.}
#'   \item{tox_excluded}{The dose is excluded for its toxicity when the total
#'     toxicity score is at least this value; \code{NA} when no total excludes
#'     it.}
#'   \item{resp_high}{The efficacy is high when the total efficacy score is at
#'     least this value.}
#'   \item{resp_excluded}{The dose is excluded for its efficacy when the total
#'     efficacy score is at most this value; \code{NA} when no total excludes
#'     it.}
#'   The attribute \code{"boundary"} holds the boundaries, an object of class
#'   \code{\link{boin_et_boundary}}, and the attribute \code{"limits"} a matrix
#'   with the limits of the total scores before they are moved to a total that
#'   the scores can give.
#'
#' @details
#'   The totals are those of the scores as given, not normalized. The decision
#'   follows from the two totals:
#'   \itemize{
#'     \item high toxicity: de-escalate;
#'     \item toxicity not high and high efficacy: stay;
#'     \item low toxicity and efficacy not high: escalate;
#'     \item otherwise: go to the next higher dose if it has not been tried, or
#'       else to the dose with the highest mean efficacy score among the
#'       current dose and its neighbors.
#'   }
#'   Which dose is given then also depends on the doses excluded, see
#'   \code{\link{boin_et_simulate}}; \code{\link{gboin_et_next}} gives the dose
#'   of the next cohort from the data of all doses.
#'
#'   With the scores \code{c(0, 1)} for both outcomes the totals are the
#'   numbers of DLTs and of responses, and the table agrees with
#'   \code{\link{boin_et_decision_table}}. Like that one, the table holds for
#'   \code{boinet_compatible = FALSE}.
#'
#' @references
#'   Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
#'   Bayesian optimal interval design for optimal dose-finding accounting for
#'   ordinal graded efficacy and toxicity in early clinical trials.
#'   Biometrical Journal, 64(7), 1178-1191. \doi{10.1002/bimj.202100263}
#'
#' @examples
#' # Toxicity grades 0 or 1, 2, 3 and 4, and stable or progressive disease,
#' # partial response and complete response
#' tab <- gboin_et_decision_table(
#'   target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
#'   score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 12
#' )
#' print(tab, cohort_size = 3)
#'
#' @seealso \code{\link{print.gboin_et_decision_table}},
#'   \code{\link{plot.gboin_et_decision_table}}, \code{\link{gboin_et_next}},
#'   \code{\link{sim_gboin_et}}, \code{\link{tite_boin_et_decision_table}}
#' @export
gboin_et_decision_table <- function(target, target_resp, score, score_resp,
                                    max_n, p_saf = NULL, p_tox = NULL,
                                    p_saf_resp = NULL, lambda1 = NULL,
                                    lambda2 = NULL, eta1 = NULL,
                                    cutoff_eli = 0.95, cutoff_eli_resp = 0.99,
                                    p_eli = NULL, p_eli_resp = NULL,
                                    prior = rep(1 / 6, 6)) {

  check_next_scores(score, "score")
  check_next_scores(score_resp, "score_resp")
  check_count(max_n, "max_n", 1L)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  bd <- gboin_et_boundary_arg(target, target_resp, p_saf, p_tox, p_saf_resp,
                              prior, lambda1, lambda2, eta1)
  eli <- boin_et_check_eli(p_eli, p_eli_resp, bd)
  n <- seq_len(as.integer(max_n))
  top_tox <- max(score)
  top_resp <- max(score_resp)

  out <- data.frame(n = n, tox_low = NA_real_, tox_high = NA_real_,
                    tox_excluded = NA_real_, resp_high = NA_real_,
                    resp_excluded = NA_real_)
  first <- function(hit, totals) if (any(hit)) min(totals[hit]) else NA_real_
  last <- function(hit, totals) if (any(hit)) max(totals[hit]) else NA_real_
  s <- r <- 0
  for (k in n) {
    # Every total score that k patients can have, compared as in the engine.
    s <- score_totals(s, score)
    r <- score_totals(r, score_resp)
    pt <- s / (top_tox * k)
    pe <- r / (top_resp * k)
    out$tox_low[k] <- last(pt <= bd$lambda1, s)
    out$tox_high[k] <- first(pt >= bd$lambda2, s)
    out$tox_excluded[k] <- first(
      gboin_et_tox_prob(s / top_tox, k, eli$p_eli) < 1 - cutoff_eli, s
    )
    out$resp_high[k] <- first(pe > bd$eta1, r)
    out$resp_excluded[k] <- last(
      gboin_et_resp_prob(r / top_resp, k, eli$p_eli_resp) <
        1 - cutoff_eli_resp, r
    )
  }

  limits <- cbind(
    tox_low = top_tox * bd$lambda1 * n,
    tox_high = top_tox * bd$lambda2 * n,
    tox_excluded = top_tox * vapply(n, function(k) {
      gboin_et_limit(function(x) gboin_et_tox_prob(x, k, eli$p_eli) -
                       (1 - cutoff_eli), k)
    }, numeric(1)),
    resp_high = top_resp * bd$eta1 * n,
    resp_excluded = top_resp * vapply(n, function(k) {
      gboin_et_limit(function(x) gboin_et_resp_prob(x, k, eli$p_eli_resp) -
                       (1 - cutoff_eli_resp), k)
    }, numeric(1))
  )
  structure(
    out,
    class = c("gboin_et_decision_table", "data.frame"),
    boundary = bd,
    limits = limits,
    score = as.numeric(score),
    score_resp = as.numeric(score_resp),
    cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp,
    p_eli = eli$p_eli,
    p_eli_resp = eli$p_eli_resp
  )
}
