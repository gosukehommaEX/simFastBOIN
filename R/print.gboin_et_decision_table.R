#' Print the Decision Table of the gBOIN-ET Design
#'
#' @description
#'   Print the total toxicity and efficacy scores at which the decision
#'   changes, for every number of patients.
#'
#' @param x
#'   An object of class \code{gboin_et_decision_table}, from
#'   \code{\link{gboin_et_decision_table}}.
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
#' tab <- gboin_et_decision_table(
#'   target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
#'   score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 18
#' )
#' print(tab, cohort_size = 3)
#'
#' @seealso \code{\link{gboin_et_decision_table}},
#'   \code{\link{plot.gboin_et_decision_table}}
#'
#' @export
print.gboin_et_decision_table <- function(x, cohort_size = NULL, ...) {

  required <- c("n", "tox_low", "tox_high", "tox_excluded", "resp_high",
                "resp_excluded")
  if (is.null(attr(x, "boundary")) || !all(required %in% names(x))) {
    return(NextMethod())
  }
  keep <- match(plot_subset(NULL, "n", x$n, cohort_size), x$n)
  bd <- attr(x, "boundary")
  scores <- function(value) {
    paste(format(value, trim = TRUE), collapse = ", ")
  }
  cat("gBOIN-ET decision table\n")
  cat("  toxicity scores : ", scores(attr(x, "score")), "\n", sep = "")
  cat("  efficacy scores : ", scores(attr(x, "score_resp")), "\n", sep = "")
  cat("  lambda1 = ", format(round(bd$lambda1, 4)),
      ", lambda2 = ", format(round(bd$lambda2, 4)),
      ", eta1 = ", format(round(bd$eta1, 4)), " (normalized mean scores)\n",
      sep = "")

  tab <- rbind(
    "Low toxicity if total score <=" = x$tox_low[keep],
    "High toxicity if total score >=" = x$tox_high[keep],
    "Excluded for toxicity if >=" = x$tox_excluded[keep],
    "High efficacy if total score >=" = x$resp_high[keep],
    "Excluded for efficacy if <=" = x$resp_excluded[keep]
  )
  shown <- format(tab, trim = TRUE)
  shown[is.na(tab)] <- "NA"
  colnames(shown) <- x$n[keep]
  cat("\nNumber of patients treated at the current dose (columns):\n")
  print(shown, quote = FALSE, right = TRUE)
  cat(gboin_et_rule_lines(), sep = "\n")
  invisible(x)
}
