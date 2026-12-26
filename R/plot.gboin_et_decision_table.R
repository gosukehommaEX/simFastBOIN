#' Plot the Decision Table of the gBOIN-ET Design
#'
#' @description
#'   Draw the limits of \code{\link{gboin_et_decision_table}} as one bar per
#'   number of patients, with one panel for the toxicity and one for the
#'   efficacy.
#'
#' @param x
#'   An object of class \code{gboin_et_decision_table}.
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
#'   Named character vector of six colors, with names \code{"tox_low"},
#'   \code{"tox_middle"}, \code{"tox_high"}, \code{"resp_low"},
#'   \code{"resp_high"} and \code{"excluded"}.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   The regions meet at the limits of the total scores, the attribute
#'   \code{"limits"} of \code{x}, and the labels give the totals that the
#'   scores can give, the columns of \code{x}. The legend reads from the
#'   toxicity to the efficacy: the decision takes one region of each panel.
#'
#'   A region too low for its label is drawn without it; the print method gives
#'   every limit.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' tab <- gboin_et_decision_table(
#'   target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
#'   score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 12
#' )
#' plot(tab, cohort_size = 3)
#'
#' @seealso \code{\link{gboin_et_decision_table}},
#'   \code{\link{print.gboin_et_decision_table}}
#'
#' @export
plot.gboin_et_decision_table <- function(x, cohort_size = NULL, text_size = 1,
                                         colors = NULL, ...) {

  colors <- plot_setup(text_size, colors, gboin_et_region_colors())
  limits <- attr(x, "limits")
  if (is.null(limits) || !all(c("n", "tox_low", "tox_high") %in% names(x))) {
    stop("'x' must be a decision table returned by gboin_et_decision_table()",
         call. = FALSE)
  }
  n <- plot_subset(NULL, "n", x$n, cohort_size)
  row <- match(n, x$n)
  tag <- function(name, sign, value) {
    ifelse(is.na(value), "",
           paste0(name, " ", sign, " ", format(value, trim = TRUE)))
  }
  region <- function(panel, name, from, to, word, at, vjust) {
    data.frame(panel = panel, n = n, region = name, ymin = from, ymax = to,
               label = word, at = at, vjust = vjust, stringsAsFactors = FALSE)
  }
  panels <- c("Total toxicity score", "Total efficacy score")
  top <- n * max(attr(x, "score"))
  gone <- limits[row, "tox_excluded"]
  gone <- ifelse(is.na(gone), top, gone)
  low <- pmin(limits[row, "tox_low"], gone)
  high <- pmin(limits[row, "tox_high"], gone)
  top_resp <- n * max(attr(x, "score_resp"))
  out <- limits[row, "resp_excluded"]
  out <- ifelse(is.na(out), 0, out)
  good <- pmax(limits[row, "resp_high"], out)
  bars <- rbind(
    region(panels[1L], "tox_low", 0, low, tag("Low", "<=", x$tox_low[row]),
           low, 1.5),
    region(panels[1L], "tox_middle", low, high, "", 0, 0),
    region(panels[1L], "tox_high", high, gone,
           tag("High", ">=", x$tox_high[row]), high, -0.6),
    region(panels[1L], "excluded", gone, top,
           tag("Excl.", ">=", x$tox_excluded[row]), gone, -0.6),
    region(panels[2L], "excluded", 0, out,
           tag("Excl.", "<=", x$resp_excluded[row]), out, 1.5),
    region(panels[2L], "resp_low", out, good, "", 0, 0),
    region(panels[2L], "resp_high", good, top_resp,
           tag("High", ">=", x$resp_high[row]), good, -0.6)
  )
  bars <- bars[bars$ymax - bars$ymin > 1e-9, , drop = FALSE]
  rownames(bars) <- NULL
  bars$panel <- factor(bars$panel, levels = panels)
  bars$region <- factor(bars$region, levels = names(colors))
  plot_region_bars(
    bars, text_size, colors, gboin_et_region_labels(),
    xlab = "Number of patients treated at the current dose",
    ylab = "Total score"
  ) +
    ggplot2::facet_wrap(~ panel)
}
