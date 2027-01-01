#' Print Random Scenarios
#'
#' @description
#'   Print how many scenarios \code{\link{random_tox_scenarios}} or
#'   \code{\link{random_tox_resp_scenarios}} generated, and the average DLT and
#'   response probabilities of the doses by the level of the MTD or the OBD.
#'
#' @param x
#'   An object of class \code{random_scenarios}.
#'
#' @param digits
#'   Integer scalar. Number of decimals. Defaults to 2.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   \code{x}, invisibly.
#'
#' @examples
#' print(random_tox_scenarios(n_scenarios = 100, n_doses = 5, target = 0.30),
#'       digits = 3)
#'
#' @seealso \code{\link{random_tox_scenarios}},
#'   \code{\link{random_tox_resp_scenarios}}
#'
#' @export
print.random_scenarios <- function(x, digits = 2, ...) {
  check_count(digits, "digits", min_value = 0L)
  what <- if (is.null(x$p_resp)) "MTD" else "OBD"
  at <- if (is.null(x$p_resp)) x$mtd else x$obd
  cat(format(x$n_scenarios, big.mark = ","), "random scenarios with",
      x$n_doses, "doses\n")
  cat("Target DLT probability:", x$target, "\n")
  if (!is.null(x$p_resp)) {
    cat("OBD: DLT probability below",
        format(x$settings$tox_limit, digits = 3),
        "and response probability above",
        format(x$settings$resp_limit + 0.05, digits = 3), "\n")
  }
  averages <- function(p) {
    groups <- sort(unique(at))
    tab <- t(vapply(groups, function(k) {
      colMeans(p[at == k, , drop = FALSE])
    }, numeric(x$n_doses)))
    out <- cbind(format(as.vector(table(at)), big.mark = ","),
                 matrix(formatC(tab, format = "f", digits = digits),
                        nrow = length(groups)))
    dimnames(out) <- list(paste(what, "at dose", groups),
                          c("Scenarios", colnames(p)))
    print(out, quote = FALSE, right = TRUE)
  }
  cat("\nAverage DLT probabilities\n")
  averages(x$p_true)
  if (!is.null(x$p_resp)) {
    cat("\nAverage response probabilities\n")
    averages(x$p_resp)
  }
  invisible(x)
}
