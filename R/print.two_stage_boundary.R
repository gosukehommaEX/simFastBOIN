#' Print the Stopping Boundaries of Stage 2
#'
#' @description
#'   Print the boundaries found by \code{\link{two_stage_boundary}} and their
#'   type I error rate and power.
#'
#' @param x
#'   An object of class \code{two_stage_boundary}.
#'
#' @param digits
#'   Integer scalar. Number of decimal places of the probabilities. Defaults
#'   to 3.
#'
#' @param ...
#'   Unused.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @details
#'   A boundary that no number of patients can reach is printed as \code{NA}.
#'
#' @examples
#' bd <- two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#' print(bd, digits = 4)
#'
#' @seealso \code{\link{two_stage_boundary}},
#'   \code{\link{plot.two_stage_boundary}}
#' @export
print.two_stage_boundary <- function(x, digits = 3, ...) {

  check_count(digits, "digits", 0L)
  num <- function(value) format(round(value, digits))
  outcomes <- function(p) {
    paste0(format(p[1L] + p[2L]), " / ", format(p[1L] + p[3L]))
  }

  cat("Futility and efficacy boundaries of Stage 2\n")
  cat("  response / DLT rate, null        : ", outcomes(x$h0), "\n", sep = "")
  cat("  response / DLT rate, alternative : ", outcomes(x$h1), "\n", sep = "")
  cat("  lambda / gamma / eta             : ", format(x$lambda), " / ",
      format(x$gamma), " / ", format(x$eta), "\n", sep = "")
  cat("  type I error rate / power        : ", num(x$oc["h0", "reject"]),
      " / ", num(x$oc["h1", "reject"]), "\n", sep = "")
  cat("  expected patients, null / alt.   : ",
      format(round(x$oc["h0", "mean_n"], 1)), " / ",
      format(round(x$oc["h1", "mean_n"], 1)), "\n", sep = "")
  cat("\n")

  tab <- t(as.matrix(x$boundary[-1L]))
  tab[tab < 0L | tab > rep(x$boundary$n, each = nrow(tab))] <- NA_integer_
  dimnames(tab) <- list(
    c("futility if # of responses <=", "  or # of DLTs >=",
      "efficacy if # of responses >=", "  and # of DLTs <="),
    x$boundary$n
  )
  cat("Number of patients at the dose (columns):\n")
  print(tab, na.print = "NA")

  invisible(x)
}
