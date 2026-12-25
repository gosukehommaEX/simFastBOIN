#' Print the Operating Characteristics of the BOIN-MC Design Across Scenarios
#'
#' @param x An object of class \code{boin_mc_oc_multi} from
#'   \code{\link{sim_boin_mc_multi}}.
#'
#' @param digits Integer scalar. Decimal places. Defaults to 1.
#'
#' @param kable Logical scalar. Print the table with \code{knitr::kable()}.
#'   Defaults to \code{FALSE}.
#'
#' @param kable_format Character scalar. Format passed to
#'   \code{knitr::kable()}. Defaults to \code{"pipe"}.
#'
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' p_resp <- cbind(c(0.10, 0.25, 0.35), c(0.25, 0.50, 0.55),
#'                 c(0.40, 0.60, 0.65))
#' scenarios <- list(
#'   Safe = list(p_true = cbind(c(0.02, 0.05, 0.10), c(0.05, 0.10, 0.20),
#'                              c(0.08, 0.15, 0.30)), p_resp = p_resp),
#'   Toxic = list(p_true = cbind(c(0.15, 0.30, 0.45), c(0.30, 0.45, 0.60),
#'                               c(0.45, 0.60, 0.70)), p_resp = p_resp)
#' )
#' res <- sim_boin_mc_multi(target = 0.30, target_resp = 0.25,
#'                          scenarios = scenarios, n_cohort = 10,
#'                          cohort_size = 3, window = 1, resp_window = 2,
#'                          accrual_rate = 3, n_trials = 100, seed = 1)
#' print(res)
#'
#' @seealso \code{\link{sim_boin_mc_multi}}
#'
#' @export
print.boin_mc_oc_multi <- function(x, digits = 1, kable = FALSE,
                                   kable_format = "pipe", ...) {

  tab <- comb_boin12_multi_table(x$results, x$scenario_names, digits = digits)

  if (kable) {
    if (!requireNamespace("knitr", quietly = TRUE)) {
      stop("Package 'knitr' is needed when 'kable' is TRUE", call. = FALSE)
    }
    print(knitr::kable(tab, format = kable_format, row.names = FALSE))
    return(invisible(x))
  }

  first <- x$results[[1L]]
  boin_mc_header(first, paste0(first$design, " operating characteristics ",
                               "across ", length(x$scenario_names),
                               " scenarios"))
  print(tab, row.names = FALSE, right = TRUE)

  invisible(x)
}
