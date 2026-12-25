#' Print the Decision Table of the TITE-BOIN-ET and TITE-gBOIN-ET Designs
#'
#' @description
#'   Print the effective sample sizes at which the decision changes for every
#'   number of events, or total score, of the two outcomes.
#'
#' @param x
#'   An object of class \code{tite_boin_et_decision_table}, from
#'   \code{\link{tite_boin_et_decision_table}}.
#'
#' @param digits
#'   Integer scalar. Number of decimals of the effective sample sizes. Lower
#'   limits are rounded up and upper limits down, so that a value within a
#'   printed limit is also within the exact one. Defaults to 2.
#'
#' @param ...
#'   Unused.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @examples
#' tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
#'                                    max_n = 12)
#' print(tab, digits = 3)
#'
#' @seealso \code{\link{tite_boin_et_decision_table}},
#'   \code{\link{plot.tite_boin_et_decision_table}}
#'
#' @export
print.tite_boin_et_decision_table <- function(x, digits = 2, ...) {

  required <- c("outcome", "total", "ess_low", "ess_high", "n_excluded")
  if (is.null(attr(x, "boundary")) || !all(required %in% names(x))) {
    return(NextMethod())
  }
  check_count(digits, "digits", 0L)
  bd <- attr(x, "boundary")
  graded <- length(attr(x, "score")) > 2L || length(attr(x, "score_resp")) > 2L
  cat(if (graded) "TITE-gBOIN-ET" else "TITE-BOIN-ET",
      " decision table, up to ",
      attr(x, "max_n"), " patients at a dose\n", sep = "")
  cat("  lambda1 = ", format(round(bd$lambda1, 4)),
      ", lambda2 = ", format(round(bd$lambda2, 4)),
      ", eta1 = ", format(round(bd$eta1, 4)), "\n", sep = "")

  number <- function(value, up) {
    unit <- 10^digits
    value <- if (up) {
      ceiling(value * unit - 1e-9) / unit
    } else {
      floor(value * unit + 1e-9) / unit
    }
    formatC(value, format = "f", digits = as.integer(digits))
  }
  low <- function(value) {
    ifelse(is.na(value), "-",
           ifelse(value <= 0, "always",
                  paste0("ESS >= ", number(value, TRUE))))
  }
  high <- function(value, sign) {
    ifelse(is.infinite(value), "always",
           ifelse(value <= 0, "-",
                  paste0("ESS ", sign, " ", number(value, FALSE))))
  }
  out_n <- function(value, sign) {
    ifelse(is.na(value), "-", paste0("n ", sign, " ", value))
  }
  tox <- x[x$outcome == "toxicity", ]
  resp <- x[x$outcome == "efficacy", ]
  shown_tox <- data.frame(
    total = format(tox$total), low = low(tox$ess_low),
    high = high(tox$ess_high, "<="),
    out = out_n(tox$n_excluded, "<="), stringsAsFactors = FALSE
  )
  names(shown_tox) <- c(if (graded) "Score" else "DLTs", "Low toxicity",
                        "High toxicity", "Excluded")
  shown_resp <- data.frame(
    total = format(resp$total), high = high(resp$ess_high, "<"),
    out = out_n(resp$n_excluded, ">="), stringsAsFactors = FALSE
  )
  names(shown_resp) <- c(if (graded) "Score" else "Responses",
                         "High efficacy", "Excluded")
  if (nrow(tox) > 0L) {
    cat("\nToxicity\n")
    print(shown_tox, row.names = FALSE, right = TRUE)
  }
  if (nrow(resp) > 0L) {
    cat("\nEfficacy\n")
    print(shown_resp, row.names = FALSE, right = TRUE)
  }
  cat(gboin_et_rule_lines(), sep = "\n")
  cat("ESS = patients with a completed assessment plus the follow-up of the",
      "pending\npatients divided by the window; n = patients treated\n")
  invisible(x)
}
