#' Decision Table of the TITE-BOIN-ET and TITE-gBOIN-ET Designs
#'
#' @description
#'   Tabulate the decision rules of the TITE-BOIN-ET design of Takeda, Morita
#'   and Taguri (2020) and of its version for graded outcomes, TITE-gBOIN-ET
#'   (Takeda et al., 2023): the effective sample sizes at which the decision
#'   changes, for every number of DLTs and of responses, or every total score,
#'   at the current dose. Such a table can be put into a protocol, so that the
#'   decision can be looked up at any time during the trial.
#'
#' @inheritParams gboin_et_decision_table
#'
#' @param max_n
#'   Integer scalar. Largest number of patients that can be treated at a single
#'   dose.
#'
#' @param score,score_resp
#'   Numeric vectors. Scores of the categories of the two outcomes, as in
#'   \code{\link{sim_tite_gboin_et}}. The default \code{c(0, 1)} gives the
#'   table of the TITE-BOIN-ET design, whose totals are the numbers of DLTs and
#'   of responses.
#'
#' @return
#'   An object of class \code{tite_boin_et_decision_table}, which is a data
#'   frame with one row per outcome and total, and the columns
#'   \item{outcome}{\code{"toxicity"} or \code{"efficacy"}.}
#'   \item{total}{Number of patients with the event observed so far, or the
#'     total of their scores.}
#'   \item{ess_low}{Toxicity: it is low when the effective sample size is at
#'     least this value. Efficacy: it is not high when the effective sample
#'     size is at least this value. \code{NA} when \code{max_n} patients do not
#'     reach it.}
#'   \item{ess_high}{Toxicity: it is high when the effective sample size is at
#'     most this value. Efficacy: it is high when the effective sample size is
#'     below this value. \code{Inf} when \code{max_n} patients cannot exceed
#'     it.}
#'   \item{n_excluded}{Toxicity: the dose is excluded while it has at most this
#'     many patients. Efficacy: the dose is excluded once it has at least this
#'     many patients. \code{NA} when the total does not exclude it.}
#'   The attribute \code{"boundary"} holds the boundaries, an object of class
#'   \code{\link{boin_et_boundary}}.
#'
#' @details
#'   The effective sample size of an outcome is the number of patients at the
#'   dose whose assessment of it is completed, those with the event included,
#'   plus the follow-up times of the pending patients divided by the length of
#'   the assessment window. It differs between the two outcomes, because their
#'   windows do. The DLT rate of the design is the number of DLTs divided by
#'   the effective sample size of the toxicity, so that the comparison with
#'   \code{lambda1} and \code{lambda2} becomes one of the effective sample size
#'   with a limit for each number of DLTs.
#'
#'   High toxicity leads to a de-escalation, high efficacy with a toxicity that
#'   is not high to a stay, low toxicity with an efficacy that is not high to
#'   an escalation; otherwise the design goes to the next higher dose if it has
#'   not been tried, or else to the dose with the highest response rate among
#'   the current dose and its neighbors. The exclusion rules count every
#'   patient treated at the dose, a pending one as a patient without the event.
#'   \code{\link{tite_boin_et_next}} and \code{\link{tite_gboin_et_next}} give
#'   the dose of the next cohort from the data of all doses.
#'
#'   The rows end with the first total that leads to the same decision for
#'   every number of patients up to \code{max_n}, because higher totals do so
#'   too.
#'
#' @references
#'   Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET: Time-to-event
#'   Bayesian optimal interval design to accelerate dose-finding based on both
#'   efficacy and toxicity outcomes. Pharmaceutical Statistics, 19,
#'   335-349. \doi{10.1002/pst.1995}
#'
#'   Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
#'   TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
#'   design to accelerate dose-finding accounting for ordinal graded efficacy
#'   and toxicity outcomes. Biometrical Journal, 65(7), 2200265.
#'   \doi{10.1002/bimj.202200265}
#'
#' @examples
#' tite_boin_et_decision_table(target = 0.30, target_resp = 0.60, max_n = 12)
#'
#' # Graded outcomes: total scores in the place of the numbers of events
#' tab <- tite_boin_et_decision_table(
#'   target = 0.47 / 1.5, target_resp = 0.95 / 1.5, max_n = 9,
#'   score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5)
#' )
#' head(tab)
#'
#' @seealso \code{\link{print.tite_boin_et_decision_table}},
#'   \code{\link{plot.tite_boin_et_decision_table}},
#'   \code{\link{tite_boin_et_next}}, \code{\link{tite_gboin_et_next}},
#'   \code{\link{boin_et_decision_table}},
#'   \code{\link{gboin_et_decision_table}}
#' @export
tite_boin_et_decision_table <- function(target, target_resp, max_n,
                                        score = c(0, 1), score_resp = c(0, 1),
                                        p_saf = NULL, p_tox = NULL,
                                        p_saf_resp = NULL, lambda1 = NULL,
                                        lambda2 = NULL, eta1 = NULL,
                                        cutoff_eli = 0.95,
                                        cutoff_eli_resp = 0.99, p_eli = NULL,
                                        p_eli_resp = NULL,
                                        prior = rep(1 / 6, 6)) {

  check_next_scores(score, "score")
  check_next_scores(score_resp, "score_resp")
  check_count(max_n, "max_n", 1L)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  bd <- gboin_et_boundary_arg(target, target_resp, p_saf, p_tox, p_saf_resp,
                              prior, lambda1, lambda2, eta1)
  eli <- boin_et_check_eli(p_eli, p_eli_resp, bd)
  max_n <- as.integer(max_n)

  s <- r <- 0
  for (k in seq_len(max_n)) {
    s <- score_totals(s, score)
    r <- score_totals(r, score_resp)
  }
  # The numbers of patients that can give a total are those from the total
  # normalized score on.
  excluded <- function(x, prob, cut, pick) {
    vapply(x, function(v) {
      k <- seq_len(max_n)
      k <- k[k >= v - 1e-9]
      hit <- k[prob(v, k) < cut]
      if (length(hit) == 0L) NA_integer_ else as.integer(pick(hit))
    }, integer(1))
  }
  x_tox <- s / max(score)
  x_resp <- r / max(score_resp)
  tox <- data.frame(
    outcome = "toxicity", total = s, ess_low = x_tox / bd$lambda1,
    ess_high = x_tox / bd$lambda2,
    n_excluded = excluded(x_tox, function(v, k) {
      gboin_et_tox_prob(v, k, eli$p_eli)
    }, 1 - cutoff_eli, max),
    stringsAsFactors = FALSE
  )
  resp <- data.frame(
    outcome = "efficacy", total = r, ess_low = x_resp / bd$eta1,
    ess_high = x_resp / bd$eta1,
    n_excluded = excluded(x_resp, function(v, k) {
      gboin_et_resp_prob(v, k, eli$p_eli_resp)
    }, 1 - cutoff_eli_resp, min),
    stringsAsFactors = FALSE
  )
  # Nothing changes after a total that is high, and excluded or not, for every
  # number of patients.
  tox_end <- which(tox$ess_high >= max_n &
                     (is.na(tox$n_excluded) | tox$n_excluded == max_n))
  if (any(tox$n_excluded == max_n, na.rm = TRUE)) {
    tox_end <- tox_end[!is.na(tox$n_excluded[tox_end])]
  }
  resp_end <- which(resp$ess_high > max_n & is.na(resp$n_excluded))
  cut_at <- function(rows, end) {
    if (length(end) > 0L) rows[seq_len(end[1L]), ] else rows
  }
  out <- rbind(cut_at(tox, tox_end), cut_at(resp, resp_end))
  is_tox <- out$outcome == "toxicity"
  out$ess_low[out$ess_low > max_n] <- NA_real_
  out$ess_high[ifelse(is_tox, out$ess_high >= max_n,
                      out$ess_high > max_n)] <- Inf
  rownames(out) <- NULL
  structure(
    out,
    class = c("tite_boin_et_decision_table", "data.frame"),
    boundary = bd,
    max_n = max_n,
    score = as.numeric(score),
    score_resp = as.numeric(score_resp),
    cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp,
    p_eli = eli$p_eli,
    p_eli_resp = eli$p_eli_resp
  )
}
