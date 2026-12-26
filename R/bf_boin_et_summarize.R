#' Summarize Simulated BF-BOIN-ET Trials
#'
#' @description
#'   Turn the matrices returned by the engine of BF-BOIN-ET and MAB-BOIN into
#'   the summaries of \code{\link{sim_bf_boin_et}} and
#'   \code{\link{sim_mab_boin}}. Internal.
#'
#' @param res List returned by \code{bf_boin_et_simulate_cpp()} or
#'   \code{mab_boin_simulate_cpp()}.
#'
#' @param mab Logical scalar. Whether the design is MAB-BOIN, which has one
#'   more reason for the end of a trial.
#'
#' @return
#'   A list with \code{summary}, a list with the components of the two
#'   functions from \code{sel_percent} to \code{stop_reason_percent}, and
#'   \code{trials}, their component \code{trials}.
#'
#' @noRd
bf_boin_et_summarize <- function(res, mab = FALSE) {
  n_doses <- ncol(res$n_pts)
  n_trials <- nrow(res$n_pts)
  dose_names <- paste0("DL", seq_len(n_doses))
  for (nm in c("n_pts", "n_bf", "n_tox", "n_resp", "n_tox_bf", "n_resp_bf")) {
    colnames(res[[nm]]) <- dose_names
  }
  reasons <- bf_boin_et_stop_reasons(mab)
  stop_reason <- reasons[res$stop_code + 1L]
  obd <- res$obd
  obd[obd == 0L] <- NA_integer_

  means <- function(m) {
    out <- colMeans(m)
    names(out) <- dose_names
    out
  }
  selected <- factor(obd, levels = seq_len(n_doses))
  sel_percent <- as.numeric(table(selected)) / n_trials * 100
  names(sel_percent) <- dose_names
  stop_reasons <- as.numeric(table(factor(stop_reason, levels = reasons))) /
    n_trials * 100
  names(stop_reasons) <- reasons

  n_pts_dose <- means(res$n_pts)
  n_bf_dose <- means(res$n_bf)
  n_tox_dose <- means(res$n_tox)
  n_resp_dose <- means(res$n_resp)

  list(
    summary = list(
      sel_percent = sel_percent,
      percent_no_obd = mean(is.na(obd)) * 100,
      percent_early_stop = mean(res$early_stop) * 100,
      n_pts_dose = n_pts_dose,
      n_bf_dose = n_bf_dose,
      n_tox_dose = n_tox_dose,
      n_resp_dose = n_resp_dose,
      n_tox_bf_dose = means(res$n_tox_bf),
      n_resp_bf_dose = means(res$n_resp_bf),
      total_n_pts = sum(n_pts_dose),
      total_n_bf = sum(n_bf_dose),
      total_n_tox = sum(n_tox_dose),
      total_n_resp = sum(n_resp_dose),
      duration = mean(res$duration),
      stop_reason_percent = stop_reasons
    ),
    trials = list(
      n_pts = res$n_pts, n_bf = res$n_bf, n_tox = res$n_tox,
      n_resp = res$n_resp, n_tox_bf = res$n_tox_bf,
      n_resp_bf = res$n_resp_bf, cohorts_used = res$cohorts_used,
      stop_reason = stop_reason, early_stop = as.logical(res$early_stop),
      obd = obd, duration = res$duration
    )
  )
}
