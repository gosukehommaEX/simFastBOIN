#' Plot the Decision Table of the TITE-BOIN-ET and TITE-gBOIN-ET Designs
#'
#' @description
#'   Draw the limits of \code{\link{tite_boin_et_decision_table}} as one bar
#'   per number of events, or total score, split into the effective sample
#'   sizes that make the toxicity low or high and the efficacy high.
#'
#' @param x
#'   An object of class \code{tite_boin_et_decision_table}.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Named character vector of the colors, with the names of
#'   \code{\link{plot.gboin_et_decision_table}}. \code{"excluded"} is the color
#'   of the marks of the exclusion rules.
#'
#' @param digits
#'   Integer scalar. Number of decimals of the limits. Lower limits are rounded
#'   up and upper limits down, so that a value within a rounded limit is within
#'   the limit. Defaults to 2.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   A bar begins at the total itself, or the total normalized score, because
#'   the patients with an event count fully in the effective sample size, and
#'   ends at \code{max_n}. The exclusion rules refer to the number of patients
#'   treated and not to the effective sample size; they are not drawn, and
#'   \code{\link{print.tite_boin_et_decision_table}} shows them.
#'
#'   A region too low for its label is drawn without it; the print method gives
#'   every limit.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
#'                                    max_n = 12)
#' plot(tab)
#'
#' @seealso \code{\link{tite_boin_et_decision_table}},
#'   \code{\link{print.tite_boin_et_decision_table}}
#'
#' @export
plot.tite_boin_et_decision_table <- function(x, text_size = 1, colors = NULL,
                                             digits = 2, ...) {

  defaults <- gboin_et_region_colors()
  colors <- plot_setup(text_size, colors, defaults[names(defaults) !=
                                                     "excluded"])
  check_count(digits, "digits", 0L)
  max_n <- attr(x, "max_n")
  if (is.null(max_n) || !all(c("outcome", "ess_low") %in% names(x))) {
    stop("'x' must be a decision table returned by ",
         "tite_boin_et_decision_table()", call. = FALSE)
  }
  tag <- function(sign, value, drawn) {
    ifelse(drawn, paste(sign, safe_decimals(value, sign == ">=", digits)), "")
  }
  region <- function(rows, panel, name, from, to, word, at, vjust) {
    data.frame(panel = panel, n = rows$total, region = name, ymin = from,
               ymax = to, label = word, at = at, vjust = vjust,
               stringsAsFactors = FALSE)
  }
  graded <- length(attr(x, "score")) > 2L || length(attr(x, "score_resp")) > 2L
  panels <- if (graded) {
    c("Toxicity: total score", "Efficacy: total score")
  } else {
    c("Toxicity: number of DLTs", "Efficacy: number of responses")
  }
  tox <- x[x$outcome == "toxicity", ]
  resp <- x[x$outcome == "efficacy", ]
  from_tox <- tox$total / max(attr(x, "score"))
  from_resp <- resp$total / max(attr(x, "score_resp"))
  high <- pmin(pmax(tox$ess_high, from_tox), max_n)
  low <- pmax(ifelse(is.na(tox$ess_low), max_n, tox$ess_low), high)
  good <- pmin(pmax(resp$ess_high, from_resp), max_n)
  bars <- rbind(
    region(tox, panels[1L], "tox_high", from_tox, high,
           tag("<=", high, high < max_n & high > from_tox), high, 1.5),
    region(tox, panels[1L], "tox_middle", high, low, "", 0, 0),
    region(tox, panels[1L], "tox_low", low, max_n,
           tag(">=", low, low > from_tox), low, -0.6),
    region(resp, panels[2L], "resp_high", from_resp, good,
           tag("<", good, good < max_n & good > from_resp), good, 1.5),
    region(resp, panels[2L], "resp_low", good, max_n, "", 0, 0)
  )
  bars <- bars[bars$ymax - bars$ymin > 1e-9, , drop = FALSE]
  rownames(bars) <- NULL
  bars$panel <- factor(bars$panel, levels = panels)
  bars$region <- factor(bars$region, levels = names(colors))
  plot_region_bars(
    bars, text_size, colors, gboin_et_region_labels()[names(colors)],
    xlab = "Observed at the current dose",
    ylab = "Effective sample size"
  ) +
    ggplot2::facet_wrap(~ panel, scales = "free_x")
}
