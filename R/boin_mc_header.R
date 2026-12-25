#' Header of the Printed BOIN-MC Results
#'
#' @param x A \code{boin_mc_oc} object.
#' @param title Character scalar. First line.
#'
#' @return \code{NULL}, invisibly. Called for its output.
#'
#' @noRd
boin_mc_header <- function(x, title) {
  set <- x$settings
  number <- function(z) format(round(z, 4))
  # The value for drug A alone, and that for the combinations when it differs
  both <- function(mono, comb) {
    if (isTRUE(all.equal(mono, comb))) return(number(mono))
    paste0(number(mono), " (drug A alone), ", number(comb), " (combination)")
  }
  cat(title, "\n", sep = "")
  cat("  target DLT rate      : ", format(x$target), "\n", sep = "")
  cat("  target response rate : ", both(x$target_resp, x$target_resp_comb),
      "\n", sep = "")
  cat("  dose levels          : ", x$n_rows, " of drug A, ", x$n_cols - 1L,
      " of drug B (B0 is drug A alone)\n", sep = "")
  cat("  trials               : ", x$n_trials, "\n", sep = "")
  cat("  cohorts per subtrial : ", set$n_cohort, " of size ",
      paste(unique(set$cohort_size), collapse = "/"), "\n", sep = "")
  cat("  lambda1/lambda2      : ", number(x$lambda1), " / ", number(x$lambda2),
      "\n", sep = "")
  cat("  eta1                 : ", both(x$eta1, x$eta1_comb), "\n", sep = "")
  cat("  windows              : ", format(set$window), " (DLT), ",
      format(set$resp_window), " (response); accrual ",
      format(set$accrual_rate), " per unit of time\n", sep = "")
  cat("  combination starts at: ",
      if (set$comb_start == "obd") {
        "the OBD of drug A alone, or below it"
      } else {
        "the lowest level of drug A"
      }, "\n", sep = "")
  if (set$boinmc_compatible) {
    cat("  rules                : the program of Takeda and Kojima\n")
  }
  cat("\n")
  invisible(NULL)
}
