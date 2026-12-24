#' Print the Decision Boundaries of the gBOIN Design
#'
#' @description
#'   Print the total toxicity scores that lead to escalation, de-escalation
#'   and elimination for every number of patients.
#'
#' @param x
#'   An object of class \code{gboin_boundary}, from
#'   \code{\link{gboin_boundary}}.
#'
#' @param cohort_size
#'   Integer scalar or \code{NULL}. When given, only the numbers of patients
#'   that are multiples of the cohort size are shown. Defaults to \code{NULL},
#'   every number of patients.
#'
#' @param ...
#'   Unused.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @examples
#' bd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
#'                      max_n = 30)
#' print(bd, cohort_size = 3)
#'
#' @seealso \code{\link{gboin_boundary}}, \code{\link{plot.gboin_boundary}}
#'
#' @export
print.gboin_boundary <- function(x, cohort_size = NULL, ...) {

  # Validate before printing anything, so that a rejected argument does not
  # leave a half-written table behind.
  keep <- seq_along(x$n)
  if (!is.null(cohort_size)) {
    check_count(cohort_size, "cohort_size", 1L)
    keep <- keep[x$n %% as.integer(cohort_size) == 0L]
  }

  largest <- max(x$score)
  cat("gBOIN decision boundaries\n")
  cat("  scores                       : ",
      paste(format(x$score, trim = TRUE), collapse = ", "), "\n", sep = "")
  cat("  target mean score            : ", format(round(x$target * largest, 4)),
      " (normalized ", format(round(x$target, 4)), ")\n", sep = "")
  cat("  lambda_e / lambda_d          : ", format(round(x$lambda_e, 4)), " / ",
      format(round(x$lambda_d, 4)), " (normalized)\n", sep = "")
  cat("  cutoff_eli                   : ", format(x$cutoff_eli), "\n", sep = "")
  if (x$extrasafe) {
    cat("  safety cutoff                : ", format(x$cutoff_eli - x$offset),
        "\n", sep = "")
  }
  cat("\n")

  if (length(keep) == 0L) {
    cat("No sample size in the table is a multiple of the cohort size.\n")
    return(invisible(x))
  }

  tab <- rbind(
    "Escalate if total score <=" = x$b_esc[keep],
    "De-escalate if total score >=" = x$b_deesc[keep],
    "Eliminate if total score >=" = x$b_elim[keep]
  )
  if (x$extrasafe) {
    tab <- rbind(tab, "Stop at the lowest dose if >=" = x$b_stop[keep])
  }
  shown <- format(tab, trim = TRUE)
  shown[is.na(tab)] <- "NA"
  colnames(shown) <- x$n[keep]
  cat("Number of patients treated at the current dose (columns):\n")
  print(shown, quote = FALSE, right = TRUE)

  invisible(x)
}
