#' Select the Optimal Dose Combination of BOIN-MC Trials
#'
#' @description
#'   Select the optimal dose of a drug A, alone or together with a drug B, from
#'   the final data of one or more trials of the BOIN-MC design of Takeda and
#'   Kojima (2026). The DLT rates are made monotone along both drugs, the
#'   maximum tolerated dose combination (MTDC) of every level of drug B bounds
#'   the candidates of that level, and the candidate with the highest
#'   estimated utility is selected.
#'
#' @inheritParams sim_boin_mc
#'
#' @param n_pts,n_tox,n_resp
#'   Numeric matrices for a single trial, with one row per level of drug A and
#'   one column per level of drug B, the first of which is drug A alone, or
#'   arrays with dimensions trial by level of drug A by level of drug B, of the
#'   patients treated, the DLTs and the responses.
#'
#' @param early_stop
#'   Logical vector or \code{NULL}. Trials that ended without an optimal dose
#'   of drug A alone, which select nothing. Defaults to \code{NULL}, no trial.
#'
#' @return
#'   A list with components
#'   \item{obd_a, obd_b}{Integer vectors, the levels of drug A and of drug B
#'     (0 for drug A alone) selected in every trial, \code{NA} when none is.}
#'   \item{mtd_a}{Integer matrix, trial by level of drug B, the level of drug A
#'     of the MTDC.}
#'   \item{tox_est}{Array of the isotonic estimates of the DLT rates.}
#'   \item{utility}{Array of the estimated utilities of the combinations with
#'     patients.}
#'
#' @details
#'   The DLT rate of every combination, tried or not, is estimated by
#'   \code{(y + 0.05) / (n + 0.1)} and made non-decreasing in both levels by
#'   the unweighted least-squares fit of bivariate isotonic regression
#'   (Dykstra and Robertson, 1982). Takeda and Kojima (2026) do not mention
#'   weights, and the program of the authors uses none. At every level of drug
#'   B the MTDC is the combination whose estimate is closest to \code{target},
#'   the one with the highest level of drug A among tied combinations.
#'
#'   The candidates are the combinations with patients, up to the MTDC of their
#'   level of drug B, whose own data meet the criteria of \code{cutoff_eli} and
#'   \code{cutoff_eli_resp}. Their utility is
#'   \deqn{\psi_{10} p_E (1 - p_T) + \psi_{11} p_E p_T +
#'     \psi_{00} (1 - p_E) (1 - p_T) + \psi_{01} (1 - p_E) p_T,}{%
#'     psi10 pE (1 - pT) + psi11 pE pT + psi00 (1 - pE) (1 - pT) +
#'     psi01 (1 - pE) pT,}
#'   with the isotonic DLT rate \eqn{p_T}{pT}, the observed response rate
#'   \eqn{p_E}{pE} and the scores \code{psi_resp_no_dlt}, \code{psi11},
#'   \code{psi00} and \code{psi_dlt_no_resp}. Ties go to the lowest sum of the
#'   two levels, then to the lowest level of drug B. The article does not
#'   say how ties are broken, or whether combinations without patients or with
#'   unacceptable data can be selected.
#'
#'   A combination without patients enters the isotonic regression with a rate
#'   of 0.5. When it has a lower level of drug A than the first combination
#'   tried at the same level of drug B, it raises the estimates of the
#'   combinations above it. With \code{boinmc_compatible = TRUE}, the rules of
#'   the program of the authors, it takes the rate of the first combination
#'   tried instead, see \code{\link{sim_boin_mc}}.
#'
#' @references
#'   Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design for
#'   monotherapy and combination therapy. Statistical Methods in Medical
#'   Research, 35(12), 2597-2614. \doi{10.1177/09622802261488216}
#'
#'   Dykstra, R. L. and Robertson, T. (1982). An algorithm for isotonic
#'   regression for two or more independent variables. The Annals of
#'   Statistics, 10(3), 708-716. \doi{10.1214/aos/1176345866}
#'
#' @examples
#' # Three levels of drug A, alone (B0) and with two levels of drug B
#' n_pts <- matrix(c(3, 9, 6,  0, 6, 3,  0, 9, 6), nrow = 3)
#' n_tox <- matrix(c(0, 1, 2,  0, 1, 1,  0, 2, 3), nrow = 3)
#' n_resp <- matrix(c(0, 3, 2,  0, 3, 1,  0, 6, 4), nrow = 3)
#' boin_mc_select_obd(n_pts, n_tox, n_resp, target = 0.30, target_resp = 0.25)
#'
#' @seealso \code{\link{sim_boin_mc}}, \code{\link{boin_mc_next_subtrial}}
#'
#' @export
boin_mc_select_obd <- function(n_pts, n_tox, n_resp, target, target_resp,
                               target_resp_comb = target_resp,
                               p_saf_resp = NULL, p_saf_resp_comb = NULL,
                               cutoff_eli = 0.95, cutoff_eli_resp = 0.95,
                               psi00 = 40, psi11 = 60, psi_resp_no_dlt = 100,
                               psi_dlt_no_resp = 0, early_stop = NULL,
                               boinmc_compatible = FALSE) {

  check_flag(boinmc_compatible, "boinmc_compatible")
  counts <- boin_mc_check_counts(n_pts, n_tox, n_resp)
  dims <- dim(counts$n_pts)
  if (is.null(early_stop)) early_stop <- rep(FALSE, dims[1L])
  if (!is.logical(early_stop) || length(early_stop) != dims[1L] ||
      anyNA(early_stop)) {
    stop("'early_stop' must be TRUE or FALSE for every trial", call. = FALSE)
  }
  set <- boin_mc_rules(
    target = target, target_resp = target_resp,
    target_resp_comb = target_resp_comb, p_saf = NULL, p_tox = NULL,
    p_saf_resp = p_saf_resp, p_saf_resp_comb = p_saf_resp_comb,
    cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
    n_elimination = 1L, comb_start = "obd", psi00 = psi00, psi11 = psi11,
    psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp,
    boinmc_compatible = boinmc_compatible, max_n = max(counts$n_pts, 1L)
  )

  res <- boin_mc_select_cpp(n_pts = counts$n_pts, n_tox = counts$n_tox,
                            n_resp = counts$n_resp, early_stop = early_stop,
                            rules = set$rules)
  if (res$not_converged > 0L) {
    warning("the isotonic estimates of ", res$not_converged, " trial(s) ",
            "did not converge", call. = FALSE)
  }
  labels <- c(list(NULL), boin_mc_labels(dims[2L], dims[3L])$dimnames)
  dimnames(res$tox_est) <- labels
  dimnames(res$utility) <- labels
  dimnames(res$mtd_a) <- labels[c(1L, 3L)]
  res[c("obd_a", "obd_b", "mtd_a", "tox_est", "utility")]
}
