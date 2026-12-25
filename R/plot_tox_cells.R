#' Draw a Table of Decisions by DLT and Patient Counts
#'
#' @description
#'   The figure of the plot methods for the decision tables of designs that
#'   decide from the number of DLTs and the number of patients at the current
#'   dose. Internal.
#'
#' @param x
#'   A character matrix of decisions, with the numbers of DLTs as row names
#'   and the numbers of patients as column names.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size.
#'
#' @param colors
#'   Named character vector of the colors, one per decision, in the order of
#'   the legend.
#'
#' @param legend_labels
#'   Named character vector of the texts of the legend.
#'
#' @return
#'   A \pkg{ggplot2} object.
#'
#' @keywords internal
#' @noRd
plot_tox_cells <- function(x, text_size, colors, legend_labels) {

  n_tox_levels <- as.integer(rownames(x))
  n_pts_levels <- as.integer(colnames(x))

  cells <- data.frame(
    n_pts = rep(n_pts_levels, each = length(n_tox_levels)),
    n_tox = rep(n_tox_levels, times = length(n_pts_levels)),
    decision = as.vector(unclass(x)),
    stringsAsFactors = FALSE
  )
  cells <- cells[!is.na(cells$decision), , drop = FALSE]
  cells$decision <- factor(cells$decision, levels = names(colors))

  ggplot2::ggplot(
    cells,
    ggplot2::aes(x = n_pts, y = n_tox, fill = decision)
  ) +
    # show.legend = TRUE keeps the legend keys of levels absent from the
    # figure, which ggplot2 3.5.0 and later otherwise leave blank.
    ggplot2::geom_tile(colour = "white", linewidth = 0.6, show.legend = TRUE) +
    ggplot2::geom_text(
      ggplot2::aes(label = decision),
      colour = "black", fontface = "bold", size = 4 * text_size
    ) +
    ggplot2::scale_fill_manual(
      values = colors, labels = legend_labels, drop = FALSE, name = NULL
    ) +
    ggplot2::scale_x_continuous(breaks = n_pts_levels, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = n_tox_levels, expand = c(0, 0)) +
    ggplot2::labs(
      x = "Number of evaluable patients treated at the current dose",
      y = "Number of patients with a DLT"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 11 * text_size),
      axis.title = ggplot2::element_text(size = 12 * text_size, face = "bold"),
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 10 * text_size),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA,
                                           linewidth = 0.8)
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE))
}
