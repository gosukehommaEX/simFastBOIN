#' Print the Operating Characteristics of BARD Across Scenarios
#'
#' @description
#'   Print the results of \code{\link{sim_bard_multi}} as one table with
#'   eleven rows per scenario.
#'
#' @param x
#'   An object of class \code{bard_oc_multi} from \code{\link{sim_bard_multi}}.
#'
#' @inheritParams print.bard_oc
#'
#' @return
#'   \code{x}, invisibly.
#'
#' @examples
#' scenarios <- list(
#'   "A" = list(p_true = c(0.04, 0.12, 0.25), p_resp = c(0.15, 0.18, 0.35)),
#'   "B" = list(p_true = c(0.04, 0.12, 0.25), p_resp = c(0.18, 0.35, 0.35))
#' )
#' res <- sim_bard_multi(
#'   target = 0.25, scenarios = scenarios, n_cohort = 6, cohort_size = 3,
#'   window = 1, accrual_rate = 3, n_earlystop = 9, n_trials = 200, seed = 1
#' )
#' print(res, percent = TRUE)
#'
#' @seealso \code{\link{sim_bard_multi}}
#' @export
print.bard_oc_multi <- function(x, digits = 1, percent = FALSE, kable = FALSE,
                                kable_format = "pipe", ...) {

  if (!is.logical(percent) || length(percent) != 1L || is.na(percent)) {
    stop("'percent' must be TRUE or FALSE", call. = FALSE)
  }

  tab <- bf_boin_et_multi_table(x$results, x$scenario_names,
                                percent = percent, digits = digits,
                                table_fun = bard_table)
  tab[] <- lapply(tab, function(column) {
    if (is.numeric(column)) {
      out <- format(column, nsmall = digits, trim = TRUE)
      out[is.na(column)] <- ""
      out
    } else {
      column
    }
  })

  if (kable) {
    if (!requireNamespace("knitr", quietly = TRUE)) {
      stop("Package 'knitr' is needed when 'kable' is TRUE", call. = FALSE)
    }
    print(knitr::kable(tab, format = kable_format, row.names = FALSE))
    return(invisible(x))
  }

  bard_header(x$results[[1L]], length(x$scenario_names))
  cat("\n")

  print(tab, row.names = FALSE, right = TRUE)

  invisible(x)
}
