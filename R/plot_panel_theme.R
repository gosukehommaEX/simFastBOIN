#' Theme of the Figures With Several Panels
#'
#' @description
#'   The look of \code{\link{plot.tite_boin_decision_table}}, shared by the
#'   figures of decision tables and boundaries with one panel per number of
#'   patients, dose or outcome.
#'
#' @param text_size
#'   Multiplier of the text sizes.
#'
#' @return
#'   A list of \pkg{ggplot2} themes.
#'
#' @keywords internal
#' @noRd
plot_panel_theme <- function(text_size) {
  list(
    ggplot2::theme_minimal(),
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 9 * text_size),
      axis.title = ggplot2::element_text(size = 11 * text_size, face = "bold"),
      strip.text = ggplot2::element_text(size = 10 * text_size, face = "bold"),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = 10 * text_size),
      legend.text = ggplot2::element_text(size = 9 * text_size),
      plot.subtitle = ggplot2::element_text(size = 10 * text_size),
      plot.caption = ggplot2::element_text(size = 9 * text_size, hjust = 0),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA,
                                           linewidth = 0.6)
    )
  )
}
