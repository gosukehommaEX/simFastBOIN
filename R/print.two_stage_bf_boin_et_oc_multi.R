#' Print Two-Stage BF-BOIN-ET Operating Characteristics Across Scenarios
#'
#' @description
#'   Display the table produced by
#'   \code{\link{sim_two_stage_bf_boin_et_multi}}, with ten rows per scenario.
#'
#' @inheritParams print.two_stage_bf_boin_et_oc
#'
#' @param x
#'   An object of class \code{two_stage_bf_boin_et_oc_multi}.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @examples
#' boundary <- two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#' scenarios <- list(
#'   "Scenario 1" = list(p_true = c(0.02, 0.05, 0.07, 0.10, 0.15),
#'                       p_resp = c(0.05, 0.08, 0.15, 0.30, 0.45)),
#'   "Scenario 7" = list(p_true = c(0.10, 0.15, 0.25, 0.35, 0.45),
#'                       p_resp = c(0.25, 0.45, 0.35, 0.30, 0.25))
#' )
#' res <- sim_two_stage_bf_boin_et_multi(
#'   target = 0.30, target_resp = 0.25, scenarios = scenarios,
#'   boundary = boundary, window = 1, accrual_rate = 3, n_trials = 100,
#'   seed = 1
#' )
#' print(res, digits = 2)
#'
#' @export
print.two_stage_bf_boin_et_oc_multi <- function(x, digits = 1,
                                                percent = FALSE,
                                                kable = FALSE,
                                                kable_format = "pipe", ...) {

  if (!is.logical(percent) || length(percent) != 1L || is.na(percent)) {
    stop("'percent' must be TRUE or FALSE", call. = FALSE)
  }

  tab <- bf_boin_et_multi_table(x$results, x$scenario_names,
                                percent = percent, digits = digits,
                                table_fun = two_stage_bf_boin_et_table)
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

  two_stage_bf_boin_et_header(x$results[[1L]], length(x$scenario_names))
  cat("\n")

  print(tab, row.names = FALSE, right = TRUE)

  invisible(x)
}
