#' Plot the Boundaries of the BOIN-ET Design
#'
#' @description
#'   Draw the regions of the observed response rate and the observed DLT rate
#'   in which the BOIN-ET design escalates, stays, de-escalates or chooses
#'   among the neighboring doses.
#'
#' @param x
#'   An object of class \code{boin_et_boundary}, from
#'   \code{\link{boin_et_boundary}}.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Named character vector of four colors, with names \code{"E"}, \code{"S"},
#'   \code{"D"} and \code{"E/S/D"}. Defaults to the palette of
#'   \code{\link{plot.boin_et_decision_table}}.
#'
#' @param digits
#'   Integer scalar. Number of decimal places of the boundaries on the axes.
#'   Defaults to 2.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   The boundaries do not depend on the number of patients, so one figure
#'   describes the rule at every sample size, and
#'   \code{\link{plot.boin_et_decision_table}} shows the counts that fall in
#'   each region. The regions also describe the designs that apply the same
#'   boundaries to other quantities than the observed rates: the estimated
#'   rates of TITE-BOIN-ET, the mean normalized scores of gBOIN-ET and the
#'   estimates of these scores in TITE-gBOIN-ET. The results of
#'   \code{\link{boin_et_simulate}}, \code{\link{tite_boin_et_simulate}},
#'   \code{\link{gboin_et_simulate}} and \code{\link{tite_gboin_et_simulate}}
#'   hold the boundaries in the component \code{boundary}; change the titles of
#'   the axes with \code{ggplot2::labs()}.
#'
#'   A rate equal to \code{lambda1} or \code{eta1} belongs to the region
#'   below, and one equal to \code{lambda2} to the region above. The rules
#'   that make a dose inadmissible depend on the number of patients and are
#'   not drawn. Requires the \pkg{ggplot2} package, which is only suggested
#'   by \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' bd <- boin_et_boundary(target = 0.30, target_resp = 0.60)
#' plot(bd)
#'
#' # The boundaries on the scale of the gBOIN-ET design
#' plot(boin_et_boundary(target = 0.47 / 1.5, target_resp = 0.95 / 1.5)) +
#'   ggplot2::labs(x = "Mean normalized efficacy score",
#'                 y = "Mean normalized toxicity score")
#'
#' @seealso \code{\link{boin_et_boundary}},
#'   \code{\link{print.boin_et_boundary}},
#'   \code{\link{plot.boin_et_decision_table}}
#'
#' @export
plot.boin_et_boundary <- function(x, text_size = 1, colors = NULL, digits = 2,
                                  ...) {

  colors <- plot_setup(text_size, colors,
                       c(E = "#0CA30C", S = "#2A78D6", D = "#EDA100",
                         "E/S/D" = "#E4DAF2"))
  check_count(digits, "digits", 0L)

  regions <- data.frame(
    region = factor(names(colors), levels = names(colors)),
    xmin = c(0, x$eta1, 0, 0),
    xmax = c(x$eta1, 1, 1, x$eta1),
    ymin = c(0, 0, x$lambda2, x$lambda1),
    ymax = c(x$lambda1, x$lambda2, 1, x$lambda2)
  )
  regions$label <- names(colors)

  legend_labels <- c(
    E = "E = escalate to the next higher dose",
    S = "S = stay at the current dose",
    D = "D = de-escalate to the next lower dose",
    "E/S/D" = "E/S/D = choose among the current and neighboring doses"
  )
  fmt <- function(v) formatC(v, format = "f", digits = as.integer(digits))
  y_at <- c(0, x$lambda1, x$lambda2, 1)
  x_at <- c(0, x$eta1, 1)

  ggplot2::ggplot(regions) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                   fill = region),
      colour = "white", linewidth = 0.6
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2,
                   label = label),
      colour = "black", fontface = "bold", size = 4 * text_size
    ) +
    ggplot2::scale_fill_manual(values = colors, labels = legend_labels,
                               name = NULL) +
    ggplot2::scale_x_continuous(
      breaks = x_at, labels = c("0", paste("eta1 =", fmt(x$eta1)), "1"),
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = y_at,
      labels = c("0", paste("lambda1 =", fmt(x$lambda1)),
                 paste("lambda2 =", fmt(x$lambda2)), "1"),
      expand = c(0, 0)
    ) +
    ggplot2::labs(x = "Observed response rate", y = "Observed DLT rate") +
    plot_panel_theme(text_size) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE))
}
