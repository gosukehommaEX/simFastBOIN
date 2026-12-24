#' Table of the Operating Characteristics of the Two-Stage BF-BOIN-ET Design
#'
#' @description
#'   The rows shown by \code{\link{print.two_stage_bf_boin_et_oc}} and, for
#'   every scenario, by \code{\link{print.two_stage_bf_boin_et_oc_multi}}.
#'
#' @param x A \code{two_stage_bf_boin_et_oc} object.
#' @param percent Logical scalar. Express the averages at each dose as
#'   percentages of the trial totals.
#'
#' @return A data frame with a column \code{Item}, one column per dose and a
#'   column \code{"Total / No OBD"}.
#'
#' @noRd
two_stage_bf_boin_et_table <- function(x, percent) {
  labels <- c("Patients treated", "Patients in Stage 1", "Patients backfilled",
              "Patients in Stage 2", "Patients with DLT",
              "Patients with response")
  parts <- c("n_pts", "n_stage1", "n_bf", "n_stage2", "n_tox", "n_resp")
  averages <- do.call(rbind, x[paste0(parts, "_dose")])
  totals <- unlist(x[paste0("total_", parts)], use.names = FALSE)
  if (percent) {
    # A trial total of 0 gives percentages of 0.
    averages <- averages / ifelse(totals > 0, totals, 1) * 100
    labels <- paste(labels, "(%)")
  }
  values <- rbind(x$p_true * 100, x$p_resp * 100, x$sel_percent,
                  x$claim_percent, averages)
  dimnames(values) <- list(NULL, paste0("DL", seq_len(x$n_doses)))
  out <- cbind(
    data.frame(
      Item = c("True DLT rate (%)", "True response rate (%)",
               "OBD selected (%)", "OBD with efficacy claimed (%)", labels),
      stringsAsFactors = FALSE
    ),
    as.data.frame(values)
  )
  out[["Total / No OBD"]] <- c(NA_real_, NA_real_, x$percent_no_obd, NA_real_,
                               totals)
  out
}
