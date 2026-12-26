#' Next Dose Combination in a Comb-BOIN12 Trial
#'
#' @description
#'   Decide the dose combination of the next cohort of a trial run with the
#'   Comb-BOIN12 design of Lu et al. (2025) from the numbers of patients, DLTs
#'   and responses at every combination. The rules are those of
#'   \code{\link{sim_comb_boin12}}, so the decisions taken during the trial are
#'   the ones whose operating characteristics it reports.
#'
#' @inheritParams comb_boin12_simulate
#' @inheritParams tite_comb_boin12_next
#'
#' @param n_pts,n_tox,n_resp
#'   Integer matrices with one row per dose level of drug A and one column per
#'   dose level of drug B. Numbers of patients treated, of patients with a DLT
#'   and of patients with a response at every combination.
#'
#' @param n_tox_resp
#'   Integer matrix of the same shape or \code{NULL}. Number of patients with
#'   both a DLT and a response. Can be left out when \code{psi00 + psi11} is
#'   100, because the utility does not depend on it then.
#'
#' @param current
#'   Integer vector of length two. Dose levels of drug A and drug B of the
#'   combination of the last cohort.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} has
#'   one row per combination, with the DLT and response rates and the
#'   desirability of every combination, the posterior probability that its mean
#'   utility exceeds the benchmark.
#'
#' @details
#'   The desirabilities are those of \code{\link{boin12_decision_table}}. When
#'   combinations tie and the design chooses at random, the function returns
#'   all of them in \code{next_dose}. The maximum number of cohorts is not
#'   checked.
#'
#'   When neither the current combination nor one allowed for the next cohort
#'   is admissible, \code{no_candidate = "nearest"} gives the nearest
#'   admissible combination, which need not be a lower one even though the DLT
#'   rate calls for a de-escalation; a remark then says so, and
#'   \code{no_candidate = "stop"} ends the trial instead.
#'
#' @references
#'   Lu, M., Zhang, J., Yuan, Y. and Lin, R. (2025). Comb-BOIN12: A
#'   utility-based Bayesian optimal interval design for dose optimization in
#'   cancer drug-combination trials. Statistics in Biopharmaceutical
#'   Research, 17(2), 266-276. \doi{10.1080/19466315.2024.2370403}
#'
#' @examples
#' # Three levels of drug A and four of drug B; the last cohort was treated at
#' # A2B1
#' n_pts  <- rbind(c(3, 0, 0, 0), c(3, 0, 0, 0), 0)
#' n_tox  <- rbind(c(0, 0, 0, 0), c(1, 0, 0, 0), 0)
#' n_resp <- rbind(c(1, 0, 0, 0), c(2, 0, 0, 0), 0)
#' x <- comb_boin12_next(target = 0.35, target_resp = 0.25, n_pts = n_pts,
#'                       n_tox = n_tox, n_resp = n_resp, current = c(2, 1))
#' x
#' x$next_dose
#'
#' @seealso \code{\link{sim_comb_boin12}}, \code{\link{plot.dose_next}}
#' @export
comb_boin12_next <- function(target, target_resp, n_pts, n_tox, n_resp,
                             current, n_tox_resp = NULL, n_earlystop = NULL,
                             n_earlystop_rule = c("with_stay", "simple"),
                             p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                             cutoff_eli_resp = 0.90, extrasafe = FALSE,
                             offset = 0.05, psi00 = 40, psi11 = 60,
                             benchmark_weight = 0.5, utility_prior = c(1, 1),
                             n_star = 6, tie_break = c("higher", "random"),
                             no_candidate = c("nearest", "stop")) {

  counts <- next_dose_count_matrix(list(n_pts = n_pts, n_tox = n_tox,
                                        n_resp = n_resp))
  n <- as.vector(counts$n_pts)
  y <- as.vector(counts$n_tox)
  x <- as.vector(counts$n_resp)
  if (is.null(n_tox_resp)) {
    if (abs(psi00 + psi11 - 100) > 1e-9) {
      stop("'n_tox_resp' is needed unless psi00 + psi11 is 100",
           call. = FALSE)
    }
    z <- pmax(0L, y + x - n)
  } else {
    z <- as.vector(next_dose_count_matrix(
      list(n_pts = n_pts, n_tox_resp = n_tox_resp)
    )$n_tox_resp)
    if (any(z > pmin(y, x)) || any(x - z > n - y)) {
      stop("'n_tox_resp' does not fit 'n_pts', 'n_tox' and 'n_resp'",
           call. = FALSE)
    }
  }
  cell <- check_current_dose(current, counts$n_pts)
  dims <- dim(counts$n_pts)

  # One completed patient per count: with both events, with a DLT only, with a
  # response only and with neither.
  times <- as.vector(rbind(z, y - z, x - z, n - y - x + z))
  total <- sum(n)
  pts <- list(
    dose = rep(rep(seq_along(n) - 1L, each = 4L), times),
    enter = numeric(total), end_tox = numeric(total),
    end_resp = numeric(total),
    dlt = rep(rep(c(1L, 1L, 0L, 0L), length(n)), times),
    resp = rep(rep(c(1L, 0L, 1L, 0L), length(n)), times)
  )
  boin12_next_dose(
    design = "Comb-BOIN12", target = target, target_resp = target_resp,
    patients = pts, time = 0, dims = dims, current = cell, window = 1,
    resp_window = 1,
    rules = list(
      min_completed_share = 0, pending_estimate = "conditional",
      pending_use = "all", n_earlystop = n_earlystop,
      n_earlystop_rule = match.arg(n_earlystop_rule), p_saf = p_saf,
      p_tox = p_tox, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, extrasafe = extrasafe,
      offset = offset, psi00 = psi00, psi11 = psi11,
      benchmark_weight = benchmark_weight, utility_prior = utility_prior,
      n_star = n_star, tie_break = match.arg(tie_break),
      no_candidate = match.arg(no_candidate), explore_from = "any"
    )
  )
}
