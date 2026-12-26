#' Plot the Decision Boundaries of the gBOIN Design
#'
#' @description
#'   Draw the boundaries of \code{\link{gboin_boundary}} as one bar per number
#'   of patients, split into the total toxicity scores that lead to
#'   escalation, to staying, to de-escalation and to elimination.
#'
#' @param x
#'   An object of class \code{gboin_boundary}.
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
#'   The regions meet at the limits of the total score, the component
#'   \code{limits} of \code{x}, and the labels give the totals that the scores
#'   can give, \code{b_esc}, \code{b_deesc} and \code{b_elim}. The bars end
#'   shortly above the largest elimination boundary, because every higher
#'   total also eliminates the dose; a line below the figure says so. The
#'   safety stopping boundary of \code{extrasafe = TRUE} is not drawn.
#'
#'   A region too low for its label is drawn without it; the print method gives
#'   every limit.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' bd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
#'                      max_n = 18)
#' plot(bd, cohort_size = 3)
#'
#' @seealso \code{\link{gboin_boundary}}, \code{\link{print.gboin_boundary}}
#'
#' @export
plot.gboin_boundary <- function(x, cohort_size = NULL, text_size = 1,
                                colors = NULL, ...) {

  colors <- plot_setup(text_size, colors,
                       c(E = "#0CA30C", S = "#2A78D6", D = "#EDA100",
                         DE = "#D03B3B"))
  n <- plot_subset(NULL, "n", x$n, cohort_size)

  esc <- x$limits[n, "esc"]
  deesc <- x$limits[n, "deesc"]
  elim <- x$limits[n, "elim"]
  full <- n * max(x$score)
  # The bars end where the counts above only repeat the elimination.
  highest <- max(full)
  if (!all(is.na(elim))) highest <- 1.15 * max(elim, na.rm = TRUE)
  top <- pmin(full, highest)
  # A dose can be eliminated below the de-escalation boundary; elimination
  # always goes first.
  elim_at <- ifelse(is.na(elim), top, elim)
  region <- function(name, from, to, word, at, vjust) {
    data.frame(n = n, region = name, ymin = from, ymax = to, label = word,
               at = at, vjust = vjust, stringsAsFactors = FALSE)
  }
  tag <- function(name, sign, value) {
    ifelse(is.na(value), "",
           paste0(name, " ", sign, format(value, trim = TRUE)))
  }
  bars <- rbind(
    region("E", 0, pmin(esc, elim_at), tag("E", "<=", x$b_esc[n]),
           pmin(esc, elim_at), 1.5),
    region("S", pmin(esc, elim_at), pmin(deesc, elim_at), "", 0, 0),
    region("D", pmin(deesc, elim_at), elim_at, tag("D", ">=", x$b_deesc[n]),
           pmin(deesc, elim_at), -0.6),
    region("DE", elim_at, top, tag("DE", ">=", x$b_elim[n]), elim_at, -0.6)
  )
  bars <- bars[bars$ymax - bars$ymin > 1e-9, , drop = FALSE]
  rownames(bars) <- NULL
  bars$region <- factor(bars$region, levels = names(colors))

  caption <- if (any(full > top + 1e-9)) {
    "Every total score above the bars also gives DE."
  } else {
    NULL
  }
  legend_labels <- c(
    E = "E = escalate to the next higher dose",
    S = "S = stay at the current dose",
    D = "D = de-escalate to the next lower dose",
    DE = "DE = de-escalate and eliminate this dose and all higher doses"
  )
  plot_region_bars(
    bars, text_size, colors, legend_labels,
    xlab = "Number of evaluable patients treated at the current dose",
    ylab = "Total toxicity score", caption = caption
  )
}
