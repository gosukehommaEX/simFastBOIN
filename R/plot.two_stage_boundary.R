#' Plot the Stopping Boundaries of Stage 2
#'
#' @description
#'   Draw the boundaries found by \code{\link{two_stage_boundary}} in two
#'   panels, one for the responses and one for the DLTs. Each bar is a look at
#'   the data, split into the counts that stop the dose for futility, that
#'   continue and that stop it for efficacy.
#'
#' @param x
#'   An object of class \code{two_stage_boundary}.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Named character vector of three colors, with names \code{"efficacy"},
#'   \code{"continue"} and \code{"futility"}. Defaults to the green and the
#'   red of \code{\link{plot.boin_decision_table}}, with gray between them.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   The dose stops for futility when either count lies in its futility
#'   region, and for efficacy only when both lie in their efficacy regions. In
#'   the trials of \code{\link{sim_two_stage_bf_boin_et}} a stop for efficacy
#'   also needs the higher utility of the two doses. A boundary that no number
#'   of patients can reach has no region.
#'
#'   The labels give the boundaries, so the figure does not rely on color
#'   alone. They become smaller with the number of looks; enlarge the figure
#'   when they are hard to read.
#'
#'   A region too low for its label is drawn without it; the print method gives
#'   every limit.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' bd <- two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#' plot(bd)
#'
#' @seealso \code{\link{two_stage_boundary}},
#'   \code{\link{print.two_stage_boundary}}
#'
#' @export
plot.two_stage_boundary <- function(x, text_size = 1, colors = NULL, ...) {

  colors <- plot_setup(text_size, colors,
                       c(efficacy = "#0CA30C", continue = "#D9D9D9",
                         futility = "#D03B3B"))
  b <- x$boundary

  # The whole numbers from 'from' to 'to' that lie in one region.
  region <- function(panel, name, from, to) {
    data.frame(panel = panel, n = b$n, from = from, to = to, region = name,
               stringsAsFactors = FALSE)
  }
  bars <- rbind(
    region("Responses", "futility", 0, b$futility_resp),
    region("Responses", "continue", b$futility_resp + 1, b$efficacy_resp - 1),
    region("Responses", "efficacy", b$efficacy_resp, b$n),
    region("DLTs", "efficacy", 0, b$efficacy_tox),
    region("DLTs", "continue", b$efficacy_tox + 1, b$futility_tox - 1),
    region("DLTs", "futility", b$futility_tox, b$n)
  )
  bars <- bars[bars$from <= bars$to, , drop = FALSE]
  rownames(bars) <- NULL
  bars$ymin <- bars$from - 0.5
  bars$ymax <- bars$to + 0.5

  # The boundary is the upper end of a region that starts at 0 and the lower
  # end of one that ends at the number of patients.
  low <- bars$from == 0
  word <- c(efficacy = "Efficacy", continue = "", futility = "Futility")
  bars$label <- ifelse(
    bars$region == "continue", "",
    paste0(word[bars$region], ifelse(low, " <=", " >="),
           ifelse(low, bars$to, bars$from))
  )
  bars$at <- ifelse(low, bars$ymax, bars$ymin)
  bars$vjust <- ifelse(low, 1.5, -0.6)
  bars$panel <- factor(bars$panel, levels = c("Responses", "DLTs"))
  bars$region <- factor(bars$region, levels = names(colors))

  legend_labels <- c(
    efficacy = paste("Efficacy: stop when both the responses and the DLTs",
                     "lie in this region"),
    continue = "Continue to the next look",
    futility = paste("Futility: stop when the responses or the DLTs lie in",
                     "this region")
  )
  plot_region_bars(bars, text_size, colors, legend_labels,
                   xlab = "Number of patients at the dose",
                   ylab = "Number of patients with the outcome") +
    ggplot2::facet_wrap(~ panel)
}
