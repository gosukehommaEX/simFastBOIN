#' Plot the Differences Between Designs
#'
#' @description
#'   Draw the result of \code{\link{oc_difference}}: one panel per quantity,
#'   with the difference from the reference design and its confidence interval
#'   in every scenario. For paired trials a pale interval shows what
#'   independent trials would have given.
#'
#' @param x
#'   An object of class \code{oc_difference}.
#'
#' @param metrics
#'   Character vector. The quantities to draw, see \code{\link{oc_compare}}.
#'   Defaults to \code{c("pct_correct", "pct_overdose_selected")}.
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
#'   \pkg{simFastBOIN}. Missing values are left out.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' scen <- list("Scenario 1" = c(0.10, 0.25, 0.40, 0.55),
#'              "Scenario 2" = c(0.05, 0.10, 0.20, 0.30))
#' truth <- oc_scenarios(scen, target = 0.30)
#' boin <- sim_boin_multi(target = 0.30, scenarios = scen, n_cohort = 10,
#'                        cohort_size = 3, n_trials = 300, seed = 1,
#'                        keep_trials = TRUE, paired = TRUE)
#' pop <- sim_pop_multi(target = 0.30, scenarios = scen, n_cohort = 10,
#'                      cohort_size = 3, n_trials = 300, seed = 1,
#'                      keep_trials = TRUE, paired = TRUE)
#' plot(oc_difference(BOIN = boin, PoP = pop, truth = truth))
#'
#' @seealso \code{\link{oc_difference}}, \code{\link{print.oc_difference}}
#'
#' @export
plot.oc_difference <- function(x,
                               metrics = c("pct_correct",
                                           "pct_overdose_selected"),
                               text_size = 1, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is needed to plot the differences", call. = FALSE)
  }
  if (!inherits(x, "oc_difference") ||
      !all(c("scenario", "design", "metric", "difference") %in% names(x))) {
    stop("'x' must be the result of oc_difference()", call. = FALSE)
  }
  oc_check_metrics(metrics)
  if (!is.numeric(text_size) || length(text_size) != 1L ||
      !is.finite(text_size) || text_size <= 0) {
    stop("'text_size' must be a single positive number", call. = FALSE)
  }
  labels <- oc_metric_labels()
  d <- as.data.frame(x)
  d <- d[d$metric %in% metrics & !is.na(d$difference), , drop = FALSE]
  if (nrow(d) == 0L) {
    stop("there is no difference to draw for these 'metrics'", call. = FALSE)
  }
  d$metric <- factor(labels[d$metric], levels = unname(labels[metrics]))
  # The scenarios, and the designs in a scenario, go from the top to the bottom.
  d$scenario <- factor(d$scenario, levels = rev(levels(d$scenario)))
  d$from_bottom <- factor(d$design, levels = rev(levels(d$design)))
  factor_ci <- ifelse(d$se > 0, (d$upper - d$difference) / d$se, 0)
  d$xmin <- d$difference - factor_ci * d$se_independent
  d$xmax <- d$difference + factor_ci * d$se_independent

  shift <- ggplot2::position_dodge(width = 0.5)
  p <- ggplot2::ggplot(d, ggplot2::aes(y = scenario, x = difference,
                                       colour = design,
                                       group = from_bottom)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4)
  if (any(d$paired)) {
    p <- p + ggplot2::geom_linerange(
      data = d[d$paired, , drop = FALSE],
      ggplot2::aes(xmin = xmin, xmax = xmax), position = shift,
      linewidth = 2.4, alpha = 0.25
    )
  }
  p +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper),
                            position = shift, linewidth = 0.9) +
    ggplot2::geom_point(position = shift, size = 2) +
    # Long titles take two lines when the text is large.
    ggplot2::facet_wrap(
      ~ metric, scales = "free_x",
      labeller = ggplot2::label_wrap_gen(width = floor(34 / text_size))
    ) +
    ggplot2::labs(
      x = paste("Difference from", d$reference[1L]), y = NULL, colour = NULL,
      caption = if (!is.null(attr(x, "n_scenarios"))) {
        "Pale: the interval for designs simulated over different scenarios"
      } else if (any(d$paired)) {
        "Pale: the interval of as many independent trials"
      }
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 10 * text_size),
      axis.title = ggplot2::element_text(size = 11 * text_size),
      strip.text = ggplot2::element_text(size = 11 * text_size,
                                         face = "bold"),
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 10 * text_size),
      plot.caption = ggplot2::element_text(size = 9 * text_size)
    )
}
