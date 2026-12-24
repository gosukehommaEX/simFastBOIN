#' Print the Operating Characteristics of the Two-Stage BF-BOIN-ET Design
#'
#' @description
#'   Display the summary produced by \code{\link{sim_two_stage_bf_boin_et}} as
#'   a table with one column per dose.
#'
#' @inheritParams print.boin_et_oc
#'
#' @param x
#'   An object of class \code{two_stage_bf_boin_et_oc}.
#'
#' @param percent
#'   Logical scalar. Express the average numbers of patients, DLTs and
#'   responses at each dose as percentages of the trial totals. Defaults to
#'   \code{FALSE}.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @examples
#' boundary <- two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#' oc <- sim_two_stage_bf_boin_et(
#'   target = 0.30, target_resp = 0.25,
#'   p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
#'   p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
#'   boundary = boundary, window = 1, accrual_rate = 3,
#'   n_trials = 200, seed = 1
#' )
#' print(oc, digits = 2)
#' print(oc, percent = TRUE)
#'
#' @export
print.two_stage_bf_boin_et_oc <- function(x, digits = 1, percent = FALSE,
                                          kable = FALSE,
                                          kable_format = "pipe", ...) {

  if (!is.logical(percent) || length(percent) != 1L || is.na(percent)) {
    stop("'percent' must be TRUE or FALSE", call. = FALSE)
  }

  tab <- two_stage_bf_boin_et_table(x, percent)
  rownames(tab) <- tab$Item
  tab <- as.matrix(tab[, -1L, drop = FALSE])
  tab <- round(tab, digits)

  if (kable) {
    if (!requireNamespace("knitr", quietly = TRUE)) {
      stop("Package 'knitr' is needed when 'kable' is TRUE", call. = FALSE)
    }
    print(knitr::kable(tab, format = kable_format, row.names = TRUE))
    return(invisible(x))
  }

  two_stage_bf_boin_et_header(x)
  cat("\n")

  print(tab, na.print = "")

  out <- x$outcome_percent
  num <- function(value) format(round(value, digits))
  cat("\nTrials without Stage 2                : ", num(out[["no_stage2"]]),
      "%\n", sep = "")
  cat("Trials stopped for futility           : ", num(out[["futility"]]),
      "%\n", sep = "")
  cat("Trials stopped for efficacy           : ", num(out[["efficacy"]]),
      "%\n", sep = "")
  cat("Average duration (Stage 1 + Stage 2)  : ", num(x$duration), " (",
      num(x$duration_stage1), " + ", num(x$duration_stage2), ")\n", sep = "")

  invisible(x)
}
