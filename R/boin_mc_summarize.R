#' Summarize Simulated BOIN-MC Trials
#'
#' @description
#'   Build the \code{boin_mc_oc} object of \code{\link{sim_boin_mc}} from the
#'   simulated trials and the selection. Internal.
#'
#' @param res The result of \code{boin_mc_simulate_cpp()}.
#' @param selection The result of \code{boin_mc_select_cpp()}.
#' @param bounds List of the boundaries.
#' @param settings List of the design parameters.
#' @param keep_trials Logical scalar. Keep the trials.
#' @param call_expr The matched call.
#'
#' @return An object of class \code{boin_mc_oc}.
#'
#' @noRd
boin_mc_summarize <- function(res, selection, bounds, settings, keep_trials,
                              call_expr) {
  p_true <- settings$p_true
  p_resp <- settings$p_resp
  n_rows <- nrow(p_true)
  n_cols <- ncol(p_true)
  n_trials <- settings$n_trials
  names <- boin_mc_labels(n_rows, n_cols)
  labels <- names$dimnames

  selected <- !is.na(selection$obd_a)
  cell <- selection$obd_a[selected] + n_rows * selection$obd_b[selected]
  sel_percent <- matrix(tabulate(cell, nbins = n_rows * n_cols) / n_trials *
                          100, n_rows, n_cols, dimnames = labels)
  avg <- function(x) {
    matrix(colMeans(matrix(as.numeric(x), nrow = n_trials)), n_rows, n_cols,
           dimnames = labels)
  }
  n_pts_dose <- avg(res$n_pts)
  n_bf_dose <- avg(res$n_bf)
  n_tox_dose <- avg(res$n_tox)
  n_resp_dose <- avg(res$n_resp)
  total_n_pts <- sum(n_pts_dose)
  percent_level <- function(x) {
    out <- tabulate(x[x > 0L], nbins = n_rows) / n_trials * 100
    names(out) <- labels[[1L]]
    out
  }
  stop_reason <- names$stop_reasons[res$stop_code + 1L]
  stop_reason_percent <- as.numeric(table(factor(stop_reason,
                                                 names$stop_reasons))) /
    n_trials * 100
  names(stop_reason_percent) <- names$stop_reasons

  # The two outcomes are independent in the utility of the article.
  utility <- settings$psi_resp_no_dlt * p_resp * (1 - p_true) +
    settings$psi11 * p_resp * p_true +
    settings$psi00 * (1 - p_resp) * (1 - p_true) +
    settings$psi_dlt_no_resp * (1 - p_resp) * p_true
  above <- p_true > settings$target + 1e-10
  true_obd <- matrix(FALSE, n_rows, n_cols)
  if (any(!above)) true_obd <- !above & utility >= max(utility[!above]) - 1e-10
  cells <- function(x) {
    out <- unname(which(x, arr.ind = TRUE))
    colnames(out) <- c("dose_a", "dose_b")
    out[, "dose_b"] <- out[, "dose_b"] - 1L
    out
  }

  out <- list(
    design = if (settings$backfill) "BOIN-MC" else "BOIN-MC without backfill",
    target = settings$target,
    target_resp = settings$target_resp,
    target_resp_comb = settings$target_resp_comb,
    p_true = matrix(p_true, n_rows, n_cols, dimnames = labels),
    p_resp = matrix(p_resp, n_rows, n_cols, dimnames = labels),
    n_rows = n_rows,
    n_cols = n_cols,
    n_trials = n_trials,
    lambda1 = bounds$lambda1,
    lambda2 = bounds$lambda2,
    eta1 = bounds$eta1,
    eta1_comb = bounds$eta1_comb,
    sel_percent = sel_percent,
    percent_no_obd = mean(!selected) * 100,
    n_pts_dose = n_pts_dose,
    n_bf_dose = n_bf_dose,
    n_tox_dose = n_tox_dose,
    n_resp_dose = n_resp_dose,
    total_n_pts = total_n_pts,
    total_n_bf = sum(n_bf_dose),
    total_n_tox = sum(n_tox_dose),
    total_n_resp = sum(n_resp_dose),
    duration = mean(res$duration),
    duration_mono = mean(res$duration_mono),
    mean_subtrials = mean(res$n_subtrials),
    mono_mtd_percent = percent_level(res$mono_mtd),
    mono_obd_percent = percent_level(res$mono_obd),
    true_obd = cells(true_obd),
    pct_true_obd_selected = if (any(true_obd)) {
      sum(sel_percent[true_obd])
    } else {
      NA_real_
    },
    pct_patients_true_obd = if (any(true_obd)) {
      sum(n_pts_dose[true_obd]) / total_n_pts * 100
    } else {
      NA_real_
    },
    overdose = list(
      cutoff = settings$target,
      combinations = cells(above),
      pct_selected = sum(sel_percent[above]),
      pct_patients = sum(n_pts_dose[above]) / total_n_pts * 100
    ),
    stop_reason_percent = stop_reason_percent,
    settings = settings,
    call = call_expr
  )
  if (keep_trials) {
    or_na <- function(x) replace(x, x == 0L, NA_integer_)
    counts <- lapply(res[c("n_pts", "n_bf", "n_tox", "n_resp")], function(x) {
      dimnames(x) <- c(list(NULL), labels)
      x
    })
    out$trials <- c(counts, list(
      mono_mtd = or_na(res$mono_mtd),
      mono_obd = or_na(res$mono_obd),
      start = or_na(res$start),
      step = c("none", "higher", "lower")[res$step + 1L],
      n_subtrials = res$n_subtrials,
      stop_reason = stop_reason,
      obd_a = selection$obd_a,
      obd_b = selection$obd_b,
      duration_mono = res$duration_mono,
      duration = res$duration
    ))
  }

  structure(out, class = "boin_mc_oc")
}
