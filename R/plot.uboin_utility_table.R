#' Plot the Utility Table of the U-BOIN Design
#'
#' @description
#'   Draw the table produced by \code{\link{uboin_utility_table}} as one panel
#'   per number of patients with both a DLT and a response. Within a panel,
#'   each cell is a pair of numbers of responses and DLTs, shaded by the
#'   posterior mean utility of the dose and labeled with it.
#'
#' @param x
#'   An object of class \code{uboin_utility_table}.
#'
#' @param n_both
#'   Integer vector or \code{NULL}. Numbers of patients with both a DLT and a
#'   response to draw, one panel each. Defaults to every number.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Character vector of three colors, with names \code{"low"} and
#'   \code{"high"}, the ends of the scale, and \code{"inadmissible"}. Defaults
#'   to the palette of \code{\link{plot.boin12_decision_table}}.
#'
#' @param digits
#'   Integer scalar. Number of decimal places of the utilities. Defaults to 1.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   The utility depends on the numbers of the four outcomes of a patient.
#'   The numbers of responses, of DLTs and of patients with both determine
#'   them, which is why the cells are spread over several panels. A cell
#'   labeled \code{"E"} marks counts that make the dose inadmissible, because
#'   it is toxic or futile, and an empty place counts that cannot occur.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' tab <- uboin_utility_table(6, tox_upper = 0.30, resp_lower = 0.20)
#' plot(tab)
#'
#' plot(tab, n_both = 0:1)
#'
#' @seealso \code{\link{uboin_utility_table}}
#'
#' @export
plot.uboin_utility_table <- function(x, n_both = NULL, text_size = 1,
                                     colors = NULL, digits = 1, ...) {

  colors <- plot_setup(text_size, colors,
                       c(low = "#EAF2FC", high = "#5C9AE4",
                         inadmissible = "#BDBDBD"))
  check_count(digits, "digits", 0L)
  required <- c("n_resp", "n_tox", "n_resp_no_tox", "utility", "admissible")
  if (!all(required %in% names(x)) || nrow(x) == 0L) {
    stop("'x' must be a table returned by uboin_utility_table()",
         call. = FALSE)
  }
  both <- x$n_resp - x$n_resp_no_tox
  n_both <- plot_subset(n_both, "n_both", both)

  keep <- both %in% n_both
  admissible <- x$admissible[keep]
  utility <- x$utility[keep]
  utility[!admissible] <- NA
  cells <- data.frame(
    n_tox = x$n_tox[keep],
    n_resp = x$n_resp[keep],
    panel = factor(paste(both[keep], "with both"),
                   levels = paste(n_both, "with both")),
    shade = utility,
    label = ifelse(admissible,
                   formatC(utility, format = "f", digits = as.integer(digits)),
                   "E"),
    stringsAsFactors = FALSE
  )

  n <- attr(x, "n", exact = TRUE)
  subtitle <- paste0(
    if (is.null(n)) "" else paste0(n, " patients. "),
    "Panels by the number of patients with both a DLT and a response"
  )
  caption <- if (any(!admissible)) {
    "E = the dose is inadmissible, because it is toxic or futile."
  } else {
    NULL
  }
  plot_count_heatmap(cells, text_size, colors,
                     title = "Posterior mean utility", scales = "fixed",
                     subtitle = subtitle, caption = caption)
}
