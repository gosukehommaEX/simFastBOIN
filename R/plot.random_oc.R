#' Plot the Results over Many Scenarios
#'
#' @description
#'   Draw the averages of \code{\link{sim_random_scenarios}} by the position of
#'   the correct dose with their 95\% confidence intervals, and the average
#'   over all scenarios as a dashed line. Several designs are drawn together
#'   by \code{\link{plot.oc_compare}}.
#'
#' @param x
#'   An object of class \code{random_oc}.
#'
#' @param metrics
#'   Character vector. The quantities to draw, one panel each, by the names of
#'   the columns of \code{x$oc}.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object.
#'
#' @details
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN}.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' scenarios <- random_tox_scenarios(n_scenarios = 1000, n_doses = 5,
#'                                   target = 0.30)
#' x <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
#'                           n_cohort = 10, cohort_size = 3)
#' plot(x)
#'
#' @seealso \code{\link{sim_random_scenarios}}, \code{\link{print.random_oc}}
#'
#' @export
plot.random_oc <- function(x,
                           metrics = c("pct_correct", "pct_patients_correct",
                                       "pct_overdose_selected",
                                       "pct_patients_overdose"),
                           text_size = 1, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is needed to plot the results", call. = FALSE)
  }
  oc_check_metrics(metrics)
  if (!is.numeric(text_size) || length(text_size) != 1L ||
      !is.finite(text_size) || text_size <= 0) {
    stop("'text_size' must be a single positive number", call. = FALSE)
  }
  labels <- oc_metric_labels()
  long <- do.call(rbind, lapply(metrics, function(m) {
    data.frame(scenario = x$oc$scenario, metric = labels[[m]],
               value = x$oc[[m]], half = stats::qnorm(0.975) * x$se[[m]],
               stringsAsFactors = FALSE)
  }))
  long$metric <- factor(long$metric, levels = unname(labels[metrics]))
  long <- long[!is.na(long$value), , drop = FALSE]
  long$half[is.na(long$half)] <- 0
  long$lower <- long$value - long$half
  long$upper <- long$value + long$half
  all <- long[long$scenario == "All scenarios", , drop = FALSE]
  if (nlevels(x$oc$scenario) > 1L) {
    long <- long[long$scenario != "All scenarios", , drop = FALSE]
  }
  ggplot2::ggplot(long, ggplot2::aes(x = scenario, y = value)) +
    ggplot2::geom_hline(data = all, ggplot2::aes(yintercept = value),
                        linetype = "dashed", colour = "grey50") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = upper),
                            colour = "#2A78D6", linewidth = 0.8) +
    ggplot2::geom_point(colour = "#2A78D6", size = 2.2) +
    # Long titles take two lines when the text is large.
    ggplot2::facet_wrap(
      ~ metric, scales = "free_y",
      labeller = ggplot2::label_wrap_gen(width = floor(34 / text_size))
    ) +
    ggplot2::labs(x = NULL, y = NULL, title = x$design,
                  caption = if (x$n_scenarios == 1L) {
                    "Dashed: value of the scenario"
                  } else {
                    paste("Dashed: average over all",
                          format(x$n_scenarios, big.mark = ","), "scenarios")
                  }) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 10 * text_size),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text = ggplot2::element_text(size = 11 * text_size,
                                         face = "bold"),
      plot.title = ggplot2::element_text(size = 12 * text_size),
      plot.caption = ggplot2::element_text(size = 9 * text_size),
      plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 16 * text_size)
    )
}
