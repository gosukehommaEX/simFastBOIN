#' Summarize Simulated BARD Trials
#'
#' @description
#'   Internal helper of \code{\link{sim_bard}}.
#'
#' @param trials The first stage from \code{backfill_simulate()}.
#' @param mtd Integer vector, the MTD of each trial, \code{NA} for none.
#' @param res The second stage from the compiled code.
#' @param stage1 The operating characteristics of the first stage.
#' @param settings The settings of the simulation.
#' @param intercept The intercepts of the logistic model.
#' @param keep_trials Logical scalar.
#' @param call_expr The matched call.
#'
#' @return An object of class \code{bard_oc}.
#'
#' @noRd
bard_summarize <- function(trials, mtd, res, stage1, settings, intercept,
                           keep_trials, call_expr) {
  n_trials <- length(mtd)
  p_true <- settings$p_true
  p_resp <- settings$p_resp
  n_doses <- length(p_true)
  dose_names <- paste0("DL", seq_len(n_doses))
  factor_names <- paste0("X", seq_along(settings$covariate_effects))

  percent <- function(x) {
    out <- tabulate(x, n_doses) / n_trials * 100
    names(out) <- dose_names
    out
  }
  dose_means <- function(m) {
    out <- colMeans(m)
    names(out) <- dose_names
    out
  }
  sel_margin <- percent(res$obd_margin)
  sel_utility <- percent(res$obd_utility)

  n_tox <- trials$n_tox + res$new_tox
  n_resp <- trials$n_resp + res$new_resp
  n_stage1_dose <- dose_means(trials$n_pts)
  n_bf_dose <- dose_means(trials$n_bf)
  n_stage2_dose <- dose_means(res$n_new)
  n_tox_dose <- dose_means(n_tox)
  n_resp_dose <- dose_means(n_resp)

  # Balance and precision of the comparison, over the trials with two doses
  # that both have patients.
  n_arm <- apply(res$outcome, c(1L, 2L), sum)
  two <- which(res$n_arms == 2L)
  used <- two[n_arm[two, 1L] > 0 & n_arm[two, 2L] > 0]
  imbalance <- rep(NA_real_, length(factor_names))
  names(imbalance) <- factor_names
  difference <- matrix(NA_real_, 2L, 2L,
                       dimnames = list(c("response", "DLT"), c("bias", "mse")))
  if (length(used) > 0L) {
    n_low <- n_arm[used, 1L]
    n_high <- n_arm[used, 2L]
    for (k in seq_along(factor_names)) {
      imbalance[k] <- mean(abs(res$with_factor[used, 1L, k] / n_low -
                                 res$with_factor[used, 2L, k] / n_high)) * 100
    }
    error <- function(columns, truth) {
      events <- apply(res$outcome[used, , columns, drop = FALSE], c(1L, 2L),
                      sum)
      high <- mtd[used]
      err <- events[, 1L] / n_low - events[, 2L] / n_high -
        (truth[high - 1L] - truth[high])
      c(mean(err), mean(err^2))
    }
    difference["response", ] <- error(3:4, p_resp)
    difference["DLT", ] <- error(c(1L, 3L), p_true)
  }

  out <- list(
    design = if (settings$backfill && settings$combine_stages &&
                 settings$randomization == "minimization") "BARD" else
                   "Two-stage BOIN",
    target = settings$target,
    p_true = p_true,
    p_resp = p_resp,
    n_doses = n_doses,
    n_trials = n_trials,
    lambda_e = trials$boundary$lambda_e,
    lambda_d = trials$boundary$lambda_d,
    sel_percent = if (settings$obd_rule == "margin") sel_margin else
      sel_utility,
    sel_percent_margin = sel_margin,
    sel_percent_utility = sel_utility,
    percent_no_obd = mean(is.na(res$obd_margin)) * 100,
    mtd_percent = percent(mtd),
    percent_no_mtd = mean(is.na(mtd)) * 100,
    percent_two_doses = length(two) / n_trials * 100,
    percent_one_dose = mean(res$n_arms == 1L) * 100,
    n_pts_dose = n_stage1_dose + n_stage2_dose,
    n_stage1_dose = n_stage1_dose,
    n_bf_dose = n_bf_dose,
    n_stage2_dose = n_stage2_dose,
    n_tox_dose = n_tox_dose,
    n_resp_dose = n_resp_dose,
    total_n_pts = sum(n_stage1_dose) + sum(n_stage2_dose),
    total_n_stage1 = sum(n_stage1_dose),
    total_n_bf = sum(n_bf_dose),
    total_n_stage2 = sum(n_stage2_dose),
    total_n_tox = sum(n_tox_dose),
    total_n_resp = sum(n_resp_dose),
    duration = mean(res$duration),
    duration_stage1 = mean(trials$duration),
    duration_stage2 = mean(res$duration - trials$duration),
    imbalance = imbalance,
    imbalance_allocation = if (length(two) > 0L) {
      mean(abs(n_arm[two, 1L] - n_arm[two, 2L]))
    } else {
      NA_real_
    },
    difference = difference,
    intercept = stats::setNames(intercept, dose_names),
    stage1 = stage1,
    settings = settings,
    call = call_expr
  )
  if (keep_trials) {
    out$trials <- list(
      n_stage1 = trials$n_pts, n_bf = trials$n_bf, n_stage2 = res$n_new,
      n_tox = n_tox, n_resp = n_resp, mtd = mtd, obd_margin = res$obd_margin,
      obd_utility = res$obd_utility, duration_stage1 = trials$duration,
      duration = res$duration,
      outcome = res$outcome, with_factor = res$with_factor
    )
    colnames(out$trials$n_stage2) <- dose_names
  }

  structure(out, class = "bard_oc")
}
