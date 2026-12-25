#' Check the Probabilities and Scores of a BF-BOIN-ET Design
#'
#' @description
#'   Validate the scenario, the targets, the probabilities behind the
#'   boundaries and the scores of the utility of \code{\link{sim_bf_boin_et}},
#'   \code{\link{sim_two_stage_bf_boin_et}}, \code{\link{sim_mab_boin}} and
#'   the functions for the next dose, and derive the boundaries.
#'   Internal.
#'
#' @param target,target_resp,p_true,p_resp,p_saf,p_tox,p_saf_resp,psi00,psi11
#'   The arguments of the calling function. With \code{p_true = NULL} there is
#'   no scenario, and \code{p_true} and \code{p_resp} are not checked.
#' @param psi_resp_no_dlt,psi_dlt_no_resp The same.
#'
#' @return
#'   A list with \code{p_saf}, \code{p_tox} and \code{p_saf_resp}, filled in
#'   when they were \code{NULL}, and the boundaries \code{lambda1},
#'   \code{lambda2} and \code{eta1}.
#'
#' @noRd
bf_boin_et_check_design <- function(target, target_resp, p_true, p_resp,
                                    p_saf, p_tox, p_saf_resp, psi00, psi11,
                                    psi_resp_no_dlt, psi_dlt_no_resp) {
  if (!is.null(p_true)) {
    check_p_true(p_true)
    if (!is.numeric(p_resp) || length(p_resp) != length(p_true) ||
        any(!is.finite(p_resp)) || any(p_resp < 0) || any(p_resp > 1)) {
      stop("'p_resp' must hold one response probability between 0 and 1 ",
           "per dose in 'p_true'", call. = FALSE)
    }
  }
  check_scalar_prob(target, "target")
  check_scalar_prob(target_resp, "target_resp")
  if (is.null(p_saf)) p_saf <- 0.6 * target
  if (is.null(p_tox)) p_tox <- 1.4 * target
  if (is.null(p_saf_resp)) p_saf_resp <- 0.6 * target_resp
  check_scalar_prob(p_saf, "p_saf")
  check_scalar_prob(p_tox, "p_tox")
  check_scalar_prob(p_saf_resp, "p_saf_resp")
  if (!(p_saf < target && target < p_tox)) {
    stop("'p_saf' < 'target' < 'p_tox' must hold", call. = FALSE)
  }
  if (!(p_saf_resp < target_resp)) {
    stop("'p_saf_resp' must be below 'target_resp'", call. = FALSE)
  }
  for (nm in c("psi00", "psi11", "psi_resp_no_dlt", "psi_dlt_no_resp")) {
    value <- get(nm)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
      stop("'", nm, "' must be a single finite number", call. = FALSE)
    }
  }

  # Boundaries of BOIN for the DLT rate and the same formula for the
  # response rate, written as in bfboinet::get.oc.backboinet().
  list(
    p_saf = p_saf,
    p_tox = p_tox,
    p_saf_resp = p_saf_resp,
    lambda1 = log((1 - p_saf) / (1 - target)) /
      log(target * (1 - p_saf) / (p_saf * (1 - target))),
    lambda2 = log((1 - target) / (1 - p_tox)) /
      log(p_tox * (1 - target) / (target * (1 - p_tox))),
    eta1 = log((1 - p_saf_resp) / (1 - target_resp)) /
      log(target_resp * (1 - p_saf_resp) / (p_saf_resp * (1 - target_resp)))
  )
}
