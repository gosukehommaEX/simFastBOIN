#' Plot Random Scenarios
#'
#' @description
#'   Draw some of the scenarios of \code{\link{random_tox_scenarios}} or
#'   \code{\link{random_tox_resp_scenarios}} as thin lines, with one panel per
#'   level of the MTD or the OBD, and the average of all scenarios of the panel
#'   as a thick line.
#'
#' @param x
#'   An object of class \code{random_scenarios}.
#'
#' @param n_curves
#'   Integer scalar. Largest number of scenarios per panel that are drawn, the
#'   first ones. Defaults to 30.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object. The dotted line marks the target DLT probability.
#'
#' @details
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN}.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' plot(random_tox_scenarios(n_scenarios = 1000, n_doses = 5, target = 0.30))
#'
#' @seealso \code{\link{random_tox_scenarios}},
#'   \code{\link{random_tox_resp_scenarios}},
#'   \code{\link{sim_random_scenarios}}
#'
#' @export
plot.random_scenarios <- function(x, n_curves = 30, text_size = 1, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is needed to plot the scenarios", call. = FALSE)
  }
  check_count(n_curves, "n_curves", 1L)
  if (!is.numeric(text_size) || length(text_size) != 1L ||
      !is.finite(text_size) || text_size <= 0) {
    stop("'text_size' must be a single positive number", call. = FALSE)
  }
  what <- if (is.null(x$p_resp)) "MTD" else "OBD"
  at <- if (is.null(x$p_resp)) x$mtd else x$obd
  groups <- sort(unique(at))
  series <- c("DLT probability", "Response probability")
  long_form <- function(p, name, curve) {
    data.frame(curve = rep(curve, times = ncol(p)),
               dose = rep(seq_len(ncol(p)), each = nrow(p)),
               value = as.vector(p),
               series = factor(name, levels = series))
  }
  curves <- averages <- NULL
  for (k in groups) {
    member <- which(at == k)
    shown <- utils::head(member, n_curves)
    for (name in series[seq_len(1L + !is.null(x$p_resp))]) {
      p <- if (name == series[1L]) x$p_true else x$p_resp
      panel <- paste(what, "at dose", k)
      curves <- rbind(curves, cbind(
        panel = panel, long_form(p[shown, , drop = FALSE], name, shown)
      ))
      averages <- rbind(averages, cbind(
        panel = panel,
        long_form(matrix(colMeans(p[member, , drop = FALSE]), 1L), name, 0L)
      ))
    }
  }
  ggplot2::ggplot(curves, ggplot2::aes(x = dose, y = value,
                                       colour = series)) +
    ggplot2::geom_line(ggplot2::aes(group = interaction(curve, series)),
                       linewidth = 0.3, alpha = 0.35) +
    ggplot2::geom_line(data = averages, linewidth = 1.1) +
    ggplot2::geom_hline(yintercept = x$target, linetype = "dotted",
                        colour = "grey40") +
    ggplot2::scale_colour_manual(
      values = stats::setNames(c("#D03B3B", "#2A78D6"), series), name = NULL
    ) +
    ggplot2::scale_x_continuous(breaks = seq_len(x$n_doses)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::facet_wrap(~ factor(panel, levels = unique(panel))) +
    ggplot2::labs(x = "Dose level", y = "Probability",
                  caption = paste("Thick: average over the scenarios.",
                                  "Dotted: target.")) +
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
