#' Table of the Operating Characteristics of BARD
#'
#' @description
#'   Internal helper of the print methods of BARD and of
#'   \code{\link{sim_bard_multi}}.
#'
#' @param x An object of class \code{bard_oc}.
#' @param percent Logical scalar. Show the numbers of patients as percentages
#'   of their totals.
#'
#' @return A data frame with one column per dose and a column of totals.
#'
#' @noRd
bard_table <- function(x, percent) {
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
  values <- rbind(x$p_true * 100, x$p_resp * 100, x$mtd_percent,
                  x$sel_percent_margin, x$sel_percent_utility, averages)
  dimnames(values) <- list(NULL, paste0("DL", seq_len(x$n_doses)))
  out <- cbind(
    data.frame(
      Item = c("True DLT rate (%)", "True response rate (%)",
               "MTD selected (%)", "OBD by response rate (%)",
               "OBD by utility (%)", labels),
      stringsAsFactors = FALSE
    ),
    as.data.frame(values)
  )
  out[["Total / None"]] <- c(NA_real_, NA_real_, x$percent_no_mtd,
                             x$percent_no_obd, x$percent_no_obd, totals)
  out
}
