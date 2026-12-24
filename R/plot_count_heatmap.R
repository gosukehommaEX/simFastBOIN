#' Draw a Quantity Over the Numbers of DLTs and Responses
#'
#' @description
#'   Draw one cell per number of responses and of DLTs, shaded by a quantity
#'   and labeled with it, for \code{\link{plot.boin12_decision_table}} and
#'   \code{\link{plot.uboin_utility_table}}. The cells of an inadmissible
#'   dose are labeled \code{"E"} and take a color of their own.
#'
#' @param cells
#'   Data frame with the columns \code{n_tox}, \code{n_resp}, \code{panel}
#'   (a factor), \code{shade} (the quantity, \code{NA} when the dose is
#'   inadmissible) and \code{label}.
#'
#' @param text_size
#'   Multiplier of the text sizes.
#'
#' @param colors
#'   Character vector named \code{"low"}, \code{"high"} and
#'   \code{"inadmissible"}.
#'
#' @param title
#'   Title of the legend.
#'
#' @param scales
#'   \code{"free"} or \code{"fixed"}, for the axes of the panels.
#'
#' @param subtitle,caption
#'   Subtitle and caption of the figure, or \code{NULL}.
#'
#' @return
#'   A \pkg{ggplot2} object.
#'
#' @keywords internal
#' @noRd
plot_count_heatmap <- function(cells, text_size, colors, title, scales,
                               subtitle = NULL, caption = NULL) {
  ggplot2::ggplot(
    cells,
    ggplot2::aes(x = n_resp, y = n_tox, fill = shade)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = label), colour = "black",
                       size = 2.8 * text_size) +
    ggplot2::facet_wrap(~ panel, scales = scales) +
    ggplot2::scale_fill_gradient(
      low = colors[["low"]], high = colors[["high"]],
      na.value = colors[["inadmissible"]], name = title
    ) +
    ggplot2::scale_x_continuous(breaks = plot_whole_breaks, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = plot_whole_breaks, expand = c(0, 0)) +
    ggplot2::labs(x = "Number of responses",
                  y = "Number of patients with a DLT",
                  subtitle = subtitle, caption = caption) +
    plot_panel_theme(text_size) +
    ggplot2::theme(
      legend.key.width = ggplot2::unit(1.6 * text_size, "cm"),
      legend.key.height = ggplot2::unit(0.3 * text_size, "cm")
    )
}
