#' Rules of the BOIN-MC Design
#'
#' @description
#'   Validate the targets, the probabilities behind the boundaries, the cutoffs
#'   and the scores of the utility of the BOIN-MC functions, and derive the
#'   boundaries and the tables read by the C++ engine. Internal.
#'
#' @param target,target_resp,target_resp_comb,p_saf,p_tox,p_saf_resp
#'   The arguments of the calling function.
#' @param p_saf_resp_comb,cutoff_eli,cutoff_eli_resp,n_elimination The same.
#' @param comb_start,psi00,psi11,psi_resp_no_dlt,psi_dlt_no_resp The same.
#' @param boinmc_compatible The same.
#' @param max_n Integer scalar. Largest number of patients at a combination.
#'
#' @return
#'   A list with \code{bounds} (\code{p_saf}, \code{p_tox}, \code{lambda1},
#'   \code{lambda2}, and \code{p_saf_resp}, \code{p_saf_resp_comb},
#'   \code{eta1} and \code{eta1_comb}) and \code{rules}, the list passed to
#'   the engine.
#'
#' @noRd
boin_mc_rules <- function(target, target_resp, target_resp_comb, p_saf, p_tox,
                          p_saf_resp, p_saf_resp_comb, cutoff_eli,
                          cutoff_eli_resp, n_elimination, comb_start, psi00,
                          psi11, psi_resp_no_dlt, psi_dlt_no_resp,
                          boinmc_compatible, max_n) {
  check_scalar_prob(target_resp_comb, "target_resp_comb")
  if (!is.null(p_saf_resp_comb)) {
    check_scalar_prob(p_saf_resp_comb, "p_saf_resp_comb")
    if (!(p_saf_resp_comb < target_resp_comb)) {
      stop("'p_saf_resp_comb' must be below 'target_resp_comb'",
           call. = FALSE)
    }
  }
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  check_count(n_elimination, "n_elimination", 1L)

  one_level <- function(target_resp, p_saf_resp) {
    bf_boin_et_check_design(
      target = target, target_resp = target_resp, p_true = target,
      p_resp = target_resp, p_saf = p_saf, p_tox = p_tox,
      p_saf_resp = p_saf_resp, psi00 = psi00, psi11 = psi11,
      psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp
    )
  }
  mono <- one_level(target_resp, p_saf_resp)
  comb <- one_level(target_resp_comb, p_saf_resp_comb)

  # The program of the authors excludes a dose when its response rate is
  # likely below the subtherapeutic probability, not the target.
  limit <- function(target_resp, p_saf_resp) {
    if (boinmc_compatible) p_saf_resp else target_resp
  }
  adm_mono <- boin_et_admissible_table(
    target, limit(target_resp, mono$p_saf_resp), cutoff_eli, cutoff_eli_resp,
    max_n
  )
  adm_comb <- boin_et_admissible_table(
    target, limit(target_resp_comb, comb$p_saf_resp), cutoff_eli,
    cutoff_eli_resp, max_n
  )

  list(
    bounds = list(
      p_saf = mono$p_saf, p_tox = mono$p_tox, lambda1 = mono$lambda1,
      lambda2 = mono$lambda2, p_saf_resp = mono$p_saf_resp,
      p_saf_resp_comb = comb$p_saf_resp, eta1 = mono$eta1,
      eta1_comb = comb$eta1
    ),
    rules = list(
      target = as.numeric(target), lambda1 = mono$lambda1,
      lambda2 = mono$lambda2, n_elimination = as.integer(n_elimination),
      tox_ok = as.integer(adm_mono$tox_ok),
      resp_ok_mono = as.integer(adm_mono$resp_ok),
      resp_ok_comb = as.integer(adm_comb$resp_ok), max_n = as.integer(max_n),
      psi00 = as.numeric(psi00), psi01 = as.numeric(psi_dlt_no_resp),
      psi10 = as.numeric(psi_resp_no_dlt), psi11 = as.numeric(psi11),
      cutoff_eli = as.numeric(cutoff_eli),
      start_lowest = comb_start == "lowest", compatible = boinmc_compatible
    )
  )
}
