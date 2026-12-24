#' Plot the Decisions of the iBOIN-ET Design
#'
#' @description
#'   Draw the decisions that follow from the boundaries of
#'   \code{\link{iboin_et_boundary}}, for given numbers of patients (rows of
#'   panels) at every dose (columns of panels). Within a panel, each cell is a
#'   pair of numbers of responses and DLTs, colored by its decision and
#'   labeled with the decision code.
#'
#' @param x
#'   An object of class \code{iboin_et_boundary}.
#'
#' @param n
#'   Integer vector or \code{NULL}. Numbers of patients to draw. Defaults to 3
#'   and 6, or to the largest number of the boundaries when it is below 3.
#'
#' @param dose
#'   Integer vector or \code{NULL}. Doses to draw. Defaults to every dose.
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
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   The boundaries depend on the dose through the prior information, so that
#'   the same counts can lead to other decisions at another dose. The figure
#'   shows the decision rule alone: the rules that exclude a dose for its
#'   toxicity or its response are arguments of \code{\link{sim_iboin_et}} and
#'   not part of the boundaries.
#'
#'   Every cell carries its decision code, so the figure does not rely on color
#'   alone. Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # Scenario 1 of Zhao, Liu and Takeda (2023)
#' bd <- iboin_et_boundary(
#'   target = 0.30, target_resp = 0.50,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, max_n = 12
#' )
#' plot(bd)
#'
#' plot(bd, n = 9, dose = c(1, 3, 5))
#'
#' @seealso \code{\link{iboin_et_boundary}},
#'   \code{\link{print.iboin_et_boundary}}
#'
#' @export
plot.iboin_et_boundary <- function(x, n = NULL, dose = NULL, text_size = 1,
                                   colors = NULL, ...) {

  colors <- plot_setup(text_size, colors,
                       c(E = "#0CA30C", S = "#2A78D6", D = "#EDA100",
                         "E/S/D" = "#E4DAF2"))
  if (is.null(n)) {
    n <- intersect(c(3L, 6L), x$n)
    if (length(n) == 0L) n <- max(x$n)
  }
  n <- plot_subset(n, "n", x$n)
  dose <- plot_subset(dose, "dose", seq_along(x$skeleton))

  blocks <- lapply(n, function(k) {
    do.call(rbind, lapply(dose, function(j) {
      grid <- expand.grid(n_resp = 0:k, n_tox = 0:k)
      responds <- grid$n_resp > x$b_resp[j, k]
      decision <- ifelse(responds, "S",
                         ifelse(grid$n_tox <= x$b_esc[j, k], "E", "E/S/D"))
      decision[grid$n_tox >= x$b_deesc[j, k]] <- "D"
      data.frame(n = k, dose = j, n_tox = grid$n_tox, n_resp = grid$n_resp,
                 decision = decision, stringsAsFactors = FALSE)
    }))
  })
  cells <- do.call(rbind, blocks)
  cells$label <- cells$decision
  cells$decision <- factor(cells$decision, levels = names(colors))
  cells$row_panel <- factor(paste(cells$n, "patients"),
                            levels = paste(n, "patients"))
  cells$dose_panel <- factor(paste("Dose", cells$dose),
                             levels = paste("Dose", dose))

  # The panels of a column share its width.
  n_across <- (max(n) + 1) * length(dose)
  plot_et_cells(cells, text_size, colors, n_across) +
    ggplot2::facet_grid(row_panel ~ dose_panel, scales = "free_y",
                        space = "free_y")
}
