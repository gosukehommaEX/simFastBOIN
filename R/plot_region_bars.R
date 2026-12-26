#' Draw the Regions of a Boundary as Bars
#'
#' @description
#'   Draw one bar per number of patients, split into the regions of the
#'   decisions, for \code{\link{plot.two_stage_boundary}},
#'   \code{\link{plot.gboin_boundary}},
#'   \code{\link{plot.gboin_et_decision_table}} and
#'   \code{\link{plot.tite_boin_et_decision_table}}. A region that is lower than
#'   9 percent of the axis goes without its label.
#'
#' @param bars
#'   Data frame with one row per region and the columns \code{n} (number of
#'   patients), \code{ymin} and \code{ymax} (limits of the region),
#'   \code{region} (a factor), \code{label}, \code{at} (height of the label)
#'   and \code{vjust}. With a column \code{panel} the figure is meant to be
#'   split into panels.
#'
#' @param text_size
#'   Multiplier of the text sizes.
#'
#' @param colors
#'   Named character vector of the colors of the regions.
#'
#' @param legend_labels
#'   Named character vector of the texts of the legend.
#'
#' @param xlab,ylab
#'   Titles of the axes.
#'
#' @param caption
#'   Caption of the figure, or \code{NULL}.
#'
#' @return
#'   A \pkg{ggplot2} object.
#'
#' @keywords internal
#' @noRd
plot_region_bars <- function(bars, text_size, colors, legend_labels, xlab,
                             ylab, caption = NULL) {
  looks <- sort(unique(bars$n))
  bars$position <- match(bars$n, looks)
  # A label is higher than a thin region, and would be cut off at the end of
  # the axis or run into the next region.
  height <- bars$ymax - bars$ymin
  bars$label[height < 0.09 * diff(range(bars$ymin, bars$ymax))] <- ""
  # Labels wider than their bars are drawn smaller.
  n_panels <- max(1, length(unique(bars$panel)))
  shrink <- min(1, 100 / (n_panels * length(looks) * max(nchar(bars$label))))
  ticks <- plot_thin_breaks(looks, n_panels, text_size)
  ggplot2::ggplot(bars) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = position - 0.46, xmax = position + 0.46,
                   ymin = ymin, ymax = ymax, fill = region),
      colour = "white", linewidth = 0.5, show.legend = TRUE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = position, y = at, label = label, vjust = vjust),
      colour = "black", fontface = "bold",
      size = 2.7 * text_size * shrink
    ) +
    ggplot2::scale_fill_manual(
      values = colors, labels = legend_labels, drop = FALSE, name = NULL
    ) +
    ggplot2::scale_x_continuous(breaks = ticks, labels = looks[ticks],
                                expand = c(0.02, 0)) +
    ggplot2::scale_y_continuous(breaks = plot_whole_breaks,
                                expand = c(0.01, 0)) +
    ggplot2::labs(x = xlab, y = ylab, caption = caption) +
    plot_panel_theme(text_size) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE))
}
