#' Header Lines of the Two-Stage BF-BOIN-ET Print Methods
#'
#' @description
#'   Print the design parameters shown above the tables of
#'   \code{\link{print.two_stage_bf_boin_et_oc}} and
#'   \code{\link{print.two_stage_bf_boin_et_oc_multi}}.
#'
#' @param x A \code{two_stage_bf_boin_et_oc} object.
#' @param n_scenarios Integer scalar or \code{NULL}. Number of scenarios, for
#'   the second method.
#'
#' @return \code{NULL}, invisibly.
#'
#' @noRd
two_stage_bf_boin_et_header <- function(x, n_scenarios = NULL) {
  set <- x$settings
  cat("Two-stage BF-BOIN-ET operating characteristics",
      if (!is.null(n_scenarios)) paste(" across", n_scenarios, "scenarios"),
      "\n", sep = "")
  cat("  target DLT rate      : ", format(x$target), "\n", sep = "")
  cat("  target response rate : ", format(x$target_resp), "\n", sep = "")
  cat("  trials", if (!is.null(n_scenarios)) " each" else "     ",
      "          : ", x$n_trials, "\n", sep = "")
  cat("  Stage 1              : ", set$n_escalation, " patients in cohorts of ",
      set$cohort_size, ", ", set$n_earlystop, " per dose with backfill\n",
      sep = "")
  cat("  backfill dose        : ",
      if (set$backfill == "utility") "highest utility" else
        "equal probability", "\n", sep = "")
  cat("  Stage 2              : ", set$n_candidates, " doses, looks at ",
      paste(x$boundary$n, collapse = "/"), " patients\n", sep = "")
  cat("  lambda1 / lambda2    : ", format(round(x$lambda1, 4)), " / ",
      format(round(x$lambda2, 4)), "\n", sep = "")
  cat("  eta1                 : ", format(round(x$eta1, 4)), "\n", sep = "")
  if (set$bfboinet_compatible) {
    cat("  rules                : those of the 'bfboinet' package\n")
  }
  invisible(NULL)
}
