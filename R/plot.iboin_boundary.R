#' Plot the Decisions of the iBOIN Design
#'
#' @description
#'   Draw the decisions that follow from the boundaries of
#'   \code{\link{iboin_boundary}} as one panel per dose. Within a panel, each
#'   cell is a pair of patient and DLT counts, colored by its decision and
#'   labeled with the decision letter, as in
#'   \code{\link{plot.boin_decision_table}}.
#'
#' @param x
#'   An object of class \code{iboin_boundary}.
#'
#' @param dose
#'   Integer vector or \code{NULL}. Doses to draw, one panel each. Defaults to
#'   every dose.
#'
#' @param cohort_size
#'   Integer scalar or \code{NULL}. When supplied, only the numbers of patients
#'   that are multiples of \code{cohort_size} are drawn.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Named character vector of four colors, with names \code{"E"}, \code{"S"},
#'   \code{"D"} and \code{"DE"}. Defaults to the palette of
#'   \code{\link{plot.boin_decision_table}}.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   The panel of a dose gives its prior DLT probability. The numbers of DLTs
#'   above the largest elimination boundary are left out, because they
#'   eliminate the dose at every number of patients drawn; a line below the
#'   figure says so. The safety stopping boundary of
#'   \code{extrasafe = TRUE} is not drawn.
#'
#'   Every cell carries its decision letter, so the figure does not rely on
#'   color alone. With many numbers of patients the cells become narrow; use
#'   \code{cohort_size} or \code{dose}, or enlarge the figure. Requires the
#'   \pkg{ggplot2} package, which is only suggested by \pkg{simFastBOIN}
#'   rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # Table 1 of Zhou et al. (2021)
#' bd <- iboin_boundary(
#'   target = 0.30, skeleton = c(0.10, 0.19, 0.30, 0.42, 0.54),
#'   prior_ess = 3, max_n = 30
#' )
#' plot(bd, cohort_size = 3)
#'
#' plot(bd, dose = c(1, 5), cohort_size = 3)
#'
#' @seealso \code{\link{iboin_boundary}}, \code{\link{print.iboin_boundary}}
#'
#' @export
plot.iboin_boundary <- function(x, dose = NULL, cohort_size = NULL,
                                text_size = 1, colors = NULL, ...) {

  colors <- plot_setup(text_size, colors,
                       c(E = "#0CA30C", S = "#2A78D6", D = "#EDA100",
                         DE = "#D03B3B"))
  dose <- plot_subset(dose, "dose", seq_along(x$skeleton))
  n <- plot_subset(NULL, "n", x$n, cohort_size)

  blocks <- lapply(dose, function(j) {
    do.call(rbind, lapply(n, function(k) {
      n_tox <- 0:k
      decision <- rep("S", k + 1L)
      decision[n_tox <= x$b_esc[j, k]] <- "E"
      decision[n_tox >= x$b_deesc[j, k]] <- "D"
      if (!is.na(x$b_elim[k])) decision[n_tox >= x$b_elim[k]] <- "DE"
      data.frame(dose = j, n = k, n_tox = n_tox, decision = decision,
                 stringsAsFactors = FALSE)
    }))
  })
  cells <- do.call(rbind, blocks)

  # Above the largest elimination boundary every count gives "DE".
  highest <- x$b_elim[n]
  highest <- if (all(is.na(highest))) max(n) else max(highest, na.rm = TRUE)
  caption <- if (any(cells$n_tox > highest)) {
    paste("More than", highest, "DLTs also give DE.")
  } else {
    NULL
  }
  cells <- cells[cells$n_tox <= highest, , drop = FALSE]
  rownames(cells) <- NULL

  panels <- paste0("Dose ", seq_along(x$skeleton), " (prior DLT rate ",
                   format(signif(x$skeleton, 3), trim = TRUE), ")")
  cells$panel <- factor(panels[cells$dose], levels = panels[dose])
  cells$n_pts <- factor(cells$n, levels = n)
  cells$decision <- factor(cells$decision, levels = names(colors))

  legend_labels <- c(
    E = "E = escalate to the next higher dose",
    S = "S = stay at the current dose",
    D = "D = de-escalate to the next lower dose",
    DE = "DE = de-escalate and eliminate this dose and all higher doses"
  )
  # Smaller letters where many cells share the width of the figure.
  across <- length(n) * ceiling(sqrt(length(dose)))
  letter_size <- 2.6 * text_size * min(1, 32 / across)

  ggplot2::ggplot(
    cells,
    ggplot2::aes(x = n_pts, y = n_tox, fill = decision)
  ) +
    # show.legend = TRUE keeps the legend keys of levels absent from the
    # figure, which ggplot2 3.5.0 and later otherwise leave blank.
    ggplot2::geom_tile(colour = "white", linewidth = 0.4, show.legend = TRUE) +
    ggplot2::geom_text(ggplot2::aes(label = decision), colour = "black",
                       fontface = "bold", size = letter_size) +
    ggplot2::facet_wrap(~ panel) +
    ggplot2::scale_fill_manual(
      values = colors, labels = legend_labels, drop = FALSE, name = NULL
    ) +
    ggplot2::scale_x_discrete(
      breaks = n[plot_thin_breaks(n, ceiling(sqrt(length(dose))), text_size)],
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(breaks = plot_whole_breaks,
                                expand = c(0, 0)) +
    ggplot2::labs(
      x = "Number of evaluable patients treated at the current dose",
      y = "Number of patients with a DLT",
      caption = caption
    ) +
    plot_panel_theme(text_size) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE))
}
