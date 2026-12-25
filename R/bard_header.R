#' Header of the Printed Operating Characteristics of BARD
#'
#' @description
#'   Internal helper of the print methods of BARD.
#'
#' @param x An object of class \code{bard_oc}.
#' @param n_scenarios Number of scenarios, or \code{NULL} for one.
#'
#' @return \code{NULL}, invisibly.
#'
#' @noRd
bard_header <- function(x, n_scenarios = NULL) {
  set <- x$settings
  cat(x$design, " operating characteristics",
      if (!is.null(n_scenarios)) paste(" across", n_scenarios, "scenarios"),
      "\n", sep = "")
  cat("  target DLT rate      : ", format(x$target), "\n", sep = "")
  cat("  trials", if (!is.null(n_scenarios)) " each" else "     ",
      "          : ", x$n_trials, "\n", sep = "")
  cat("  lambda_e / lambda_d  : ", format(round(x$lambda_e, 4)), " / ",
      format(round(x$lambda_d, 4)), "\n", sep = "")
  cat("  Stage 1              : up to ", set$max_total_pts, " patients, ",
      if (set$backfill) paste("backfill up to", set$n_cap, "per dose") else
        "no backfill", "\n", sep = "")
  cat("  Stage 2              : ", set$n2, " patients ",
      if (set$combine_stages) "with those of Stage 1" else
        "without those of Stage 1", "\n", sep = "")
  cat("  randomization        : ",
      if (set$randomization == "minimization") {
        paste0("minimization with probability ", format(set$prob_min))
      } else {
        "simple, equal numbers"
      }, "\n", sep = "")
  invisible(NULL)
}
