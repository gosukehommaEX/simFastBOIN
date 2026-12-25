#' Plot a PoP Decision Table
#'
#' @description
#'   Draw the decision table produced by \code{\link{pop_decision_table}} as a
#'   grid of colored cells, one per pair of DLT and patient counts, with the
#'   decision letters in each cell.
#'
#' @param x
#'   An object of class \code{pop_decision_table}.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Named character vector of five colors, with names \code{"E"},
#'   \code{"S"}, \code{"D"}, \code{"EE"} and \code{"DE"}. Defaults to the
#'   palette of \code{\link{plot.boin_decision_table}} with a darker green for
#'   \code{"EE"}.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   Every cell carries its decision letters, so the figure does not rely on
#'   color alone to convey the decision and remains readable in grayscale.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' plot(pop_decision_table(target = 0.25, max_n = 18))
#'
#' @seealso \code{\link{pop_decision_table}}
#'
#' @export
plot.pop_decision_table <- function(x, text_size = 1, colors = NULL, ...) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is needed to plot a decision table", call. = FALSE)
  }
  if (!is.numeric(text_size) || length(text_size) != 1L ||
      !is.finite(text_size) || text_size <= 0) {
    stop("'text_size' must be a single positive number", call. = FALSE)
  }

  levels_decision <- c("EE", "E", "S", "D", "DE")
  if (is.null(colors)) {
    colors <- c(EE = "#067A5B", E = "#0CA30C", S = "#2A78D6", D = "#EDA100",
                DE = "#D03B3B")
  }
  if (!is.character(colors) || !all(levels_decision %in% names(colors))) {
    stop("'colors' must be a character vector named 'E', 'S', 'D', 'EE' and ",
         "'DE'", call. = FALSE)
  }

  legend_labels <- c(
    EE = "EE = escalate and exclude this dose and all lower doses",
    E = "E = escalate to the next higher dose",
    S = "S = stay at the current dose",
    D = "D = de-escalate to the next lower dose",
    DE = "DE = de-escalate and exclude this dose and all higher doses"
  )
  plot_tox_cells(x, text_size, colors[levels_decision], legend_labels)
}
