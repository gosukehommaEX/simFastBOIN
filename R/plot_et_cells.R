#' Draw the Decisions of a BOIN-ET Design
#'
#' @description
#'   Draw one cell per number of responses and of DLTs, colored by the
#'   decision, for \code{\link{plot.boin_et_decision_table}} and
#'   \code{\link{plot.iboin_et_boundary}}.
#'
#' @param cells
#'   Data frame with the columns \code{n}, \code{n_tox}, \code{n_resp},
#'   \code{decision} (a factor) and \code{label}, and the columns of the
#'   panels.
#'
#' @param text_size
#'   Multiplier of the text sizes.
#'
#' @param colors
#'   Named character vector of the colors of the decisions.
#'
#' @param n_across
#'   Number of columns of cells next to each other that the size of the
#'   labels allows for.
#'
#' @param caption
#'   Caption of the figure, or \code{NULL}.
#'
#' @return
#'   A \pkg{ggplot2} object without panels.
#'
#' @keywords internal
#' @noRd
plot_et_cells <- function(cells, text_size, colors, n_across, caption = NULL) {

  legend_labels <- c(
    E = "E = escalate to the next higher dose",
    S = "S = stay at the current dose",
    D = "D = de-escalate to the next lower dose",
    "E/S/D" = "E/S/D = choose among the current and neighboring doses"
  )
  # Smaller labels where many cells share the width of the figure, first of
  # all the long ones.
  room <- ifelse(nchar(cells$label) > 2L, 18, 30)
  cells$cell_size <- 2.8 * text_size * pmin(1, room / n_across)

  ggplot2::ggplot(
    cells,
    ggplot2::aes(x = n_resp, y = n_tox, fill = decision)
  ) +
    # show.legend = TRUE keeps the legend keys of levels absent from the
    # figure, which ggplot2 3.5.0 and later otherwise leave blank.
    ggplot2::geom_tile(colour = "white", linewidth = 0.5, show.legend = TRUE) +
    ggplot2::geom_text(
      ggplot2::aes(label = label, size = cell_size),
      colour = "black", fontface = "bold"
    ) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_fill_manual(
      values = colors, labels = legend_labels, drop = FALSE, name = NULL
    ) +
    ggplot2::scale_x_continuous(breaks = plot_whole_breaks, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = plot_whole_breaks, expand = c(0, 0)) +
    ggplot2::labs(x = "Number of responses",
                  y = "Number of patients with a DLT",
                  caption = caption) +
    plot_panel_theme(text_size) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE))
}
