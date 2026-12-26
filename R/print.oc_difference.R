#' Print the Differences Between Designs
#'
#' @description
#'   Print the result of \code{\link{oc_difference}}: one block per scenario
#'   and design, with one row per quantity.
#'
#' @param x
#'   An object of class \code{oc_difference}.
#'
#' @param metrics
#'   Character vector. The quantities to show, see \code{\link{oc_compare}}.
#'   Defaults to \code{c("pct_correct", "pct_patients_correct",
#'   "pct_overdose_selected", "n_pts_overdose", "pct_no_selection",
#'   "total_n_pts", "duration")}.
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
#' scen <- list(c(0.10, 0.25, 0.40, 0.55))
#' truth <- oc_scenarios(scen, target = 0.30)
#' a <- sim_boin(target = 0.30, p_true = scen[[1]], n_cohort = 10,
#'               cohort_size = 3, n_trials = 300, seed = 1,
#'               keep_trials = TRUE, paired = TRUE)
#' b <- sim_boin(target = 0.30, p_true = scen[[1]], n_cohort = 10,
#'               cohort_size = 3, n_trials = 300, seed = 1,
#'               n_earlystop = 30, keep_trials = TRUE, paired = TRUE)
#' print(oc_difference("Stop at 18" = a, "Stop at 30" = b, truth = truth),
#'       metrics = c("pct_correct", "total_n_pts"))
#'
#' @seealso \code{\link{oc_difference}}, \code{\link{plot.oc_difference}}
#'
#' @export
print.oc_difference <- function(x,
                                metrics = c("pct_correct",
                                            "pct_patients_correct",
                                            "pct_overdose_selected",
                                            "n_pts_overdose",
                                            "pct_no_selection",
                                            "total_n_pts", "duration"),
                                digits = 2, ...) {
  if (!inherits(x, "oc_difference")) {
    stop("'x' must be the result of oc_difference()", call. = FALSE)
  }
  required <- c("scenario", "design", "reference", "metric", "value",
                "value_reference", "difference", "se", "lower", "upper",
                "paired", "correlation", "efficiency")
  if (!all(required %in% names(x))) return(NextMethod())
  oc_check_metrics(metrics)
  check_count(digits, "digits", min_value = 0L)
  labels <- oc_metric_labels()
  fmt <- function(v, d = digits) {
    ifelse(is.na(v), "-", formatC(v, format = "f", digits = d))
  }
  level <- attr(x, "conf_level")
  level <- if (is.null(level)) "" else paste0(format(100 * level), "% ")

  cat("Difference from the reference design\n")
  if (!is.null(attr(x, "overdose_cutoff"))) {
    cat("Overdose: true DLT probability above", attr(x, "overdose_cutoff"),
        "\n")
  }
  blocks <- unique(data.frame(scenario = as.character(x$scenario),
                              design = as.character(x$design),
                              stringsAsFactors = FALSE))
  for (i in seq_len(nrow(blocks))) {
    d <- x[x$scenario == blocks$scenario[i] & x$design == blocks$design[i] &
             x$metric %in% metrics & !is.na(x$difference), , drop = FALSE]
    d <- d[order(match(d$metric, metrics)), , drop = FALSE]
    if (nrow(d) == 0L) next
    tab <- cbind(fmt(d$value), fmt(d$value_reference), fmt(d$difference),
                 fmt(d$se, digits + 1L),
                 paste0("[", fmt(d$lower), ", ", fmt(d$upper), "]"))
    colnames(tab) <- c("Design", "Reference", "Difference", "SE",
                       paste0(level, "CI"))
    if (any(d$paired)) {
      tab <- cbind(tab, Correlation = fmt(d$correlation, 2L),
                   Efficiency = fmt(d$efficiency, 1L))
    }
    rownames(tab) <- labels[d$metric]
    cat("\n", blocks$scenario[i], ": ", blocks$design[i], " - ",
        d$reference[1L], if (d$paired[1L]) " (paired trials)" else
          " (independent trials)", "\n", sep = "")
    print(tab, quote = FALSE, right = TRUE)
  }
  invisible(x)
}
