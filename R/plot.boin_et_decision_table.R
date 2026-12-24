#' Plot a BOIN-ET Decision Table
#'
#' @description
#'   Draw the decision table produced by \code{\link{boin_et_decision_table}}
#'   as one panel per number of patients. Within a panel, each cell is a pair
#'   of numbers of responses and DLTs, colored by its decision and labeled
#'   with the decision code.
#'
#' @param x
#'   An object of class \code{boin_et_decision_table}.
#'
#' @param n
#'   Integer vector or \code{NULL}. Numbers of patients to draw, one panel
#'   each. Defaults to every number in the table.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Named character vector of four colors, with names \code{"E"}, \code{"S"},
#'   \code{"D"} and \code{"E/S/D"}. Defaults to the palette of
#'   \code{\link{plot.boin_decision_table}} with a pale violet for
#'   \code{"E/S/D"}.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   An asterisk marks the counts for which the dose is no longer admissible,
#'   as in \code{\link{print.boin_et_decision_table}}. Every cell carries its
#'   decision code, so the figure does not rely on color alone. The labels
#'   become smaller with the number of patients; draw fewer panels through
#'   \code{n} or enlarge the figure when they are hard to read. Requires the
#'   \pkg{ggplot2} package, which is only suggested by \pkg{simFastBOIN}
#'   rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # Table 2 of Takeda et al. (2018)
#' tab <- boin_et_decision_table(target = 0.30, target_resp = 0.60, n = c(3, 6))
#' plot(tab)
#'
#' plot(tab, n = 6)
#'
#' @seealso \code{\link{boin_et_decision_table}},
#'   \code{\link{print.boin_et_decision_table}},
#'   \code{\link{plot.boin_et_boundary}}
#'
#' @export
plot.boin_et_decision_table <- function(x, n = NULL, text_size = 1,
                                        colors = NULL, ...) {

  colors <- plot_setup(text_size, colors,
                       c(E = "#0CA30C", S = "#2A78D6", D = "#EDA100",
                         "E/S/D" = "#E4DAF2"))
  required <- c("n", "n_tox", "n_resp", "decision", "tox_excluded",
                "resp_excluded")
  if (!all(required %in% names(x))) {
    stop("'x' must be a decision table returned by boin_et_decision_table()",
         call. = FALSE)
  }
  n <- plot_subset(n, "n", x$n)

  keep <- x$n %in% n
  excluded <- x$tox_excluded[keep] | x$resp_excluded[keep]
  cells <- data.frame(
    n = x$n[keep],
    n_tox = x$n_tox[keep],
    n_resp = x$n_resp[keep],
    decision = factor(x$decision[keep], levels = names(colors)),
    label = paste0(x$decision[keep], ifelse(excluded, "*", "")),
    panel = factor(paste(x$n[keep], "patients"), levels = paste(n, "patients")),
    stringsAsFactors = FALSE
  )
  caption <- if (any(excluded)) "* The dose is no longer admissible" else NULL

  # The panels stand next to each other in about the square root of their
  # number of columns.
  n_across <- (cells$n + 1) * ceiling(sqrt(length(n)))
  plot_et_cells(cells, text_size, colors, n_across, caption) +
    ggplot2::facet_wrap(~ panel, scales = "free")
}
