#' Plot the Desirability Score Table of the BOIN12 Design
#'
#' @description
#'   Draw the table produced by \code{\link{boin12_decision_table}} as one
#'   panel per number of patients. Within a panel, each cell is a pair of
#'   numbers of responses and DLTs, shaded by the desirability of the dose and
#'   labeled with it.
#'
#' @param x
#'   An object of class \code{boin12_decision_table}.
#'
#' @param n
#'   Integer vector or \code{NULL}. Numbers of patients to draw. Defaults to
#'   every number in the table but 0, whose score is given below the figure.
#'
#' @param value
#'   Character scalar. \code{"score"} (the default) for the rank-based
#'   desirability score, or \code{"desirability"} for the posterior
#'   probability that the utility of the dose exceeds the benchmark.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure.
#'   Defaults to 1.
#'
#' @param colors
#'   Character vector of three colors, with names \code{"low"} and
#'   \code{"high"}, the ends of the scale, and \code{"inadmissible"}. Defaults
#'   to shades of blue, and gray for an inadmissible dose.
#'
#' @param digits
#'   Integer scalar. Number of decimal places of the labels for
#'   \code{value = "desirability"}. Defaults to 2.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   A cell labeled \code{"E"} marks counts that make the dose inadmissible,
#'   as in \code{\link{print.boin12_decision_table}} and in Table 3 of Lin et
#'   al. (2020). When \code{psi00 + psi11} is not 100, the desirability also
#'   depends on the number of patients with both a DLT and a response, and
#'   every such number has a panel of its own; choose one number of patients
#'   through \code{n} to keep the figure readable.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @references
#'   Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
#'   optimal interval phase I/II trial design for utility-based dose finding
#'   in immunotherapy and targeted therapies. JCO Precision Oncology, 4,
#'   1393-1402. \doi{10.1200/PO.20.00257}
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # Table 3 of Lin et al. (2020)
#' tab <- boin12_decision_table(target = 0.35, target_resp = 0.25)
#' plot(tab)
#'
#' plot(tab, n = 6, value = "desirability")
#'
#' @seealso \code{\link{boin12_decision_table}},
#'   \code{\link{print.boin12_decision_table}}
#'
#' @export
plot.boin12_decision_table <- function(x, n = NULL,
                                       value = c("score", "desirability"),
                                       text_size = 1, colors = NULL,
                                       digits = 2, ...) {

  colors <- plot_setup(text_size, colors,
                       c(low = "#EAF2FC", high = "#5C9AE4",
                         inadmissible = "#BDBDBD"))
  value <- match.arg(value)
  check_count(digits, "digits", 0L)
  required <- c("n", "n_tox", "n_resp", "admissible", "desirability", "score")
  if (!all(required %in% names(x))) {
    stop("'x' must be a table returned by boin12_decision_table()",
         call. = FALSE)
  }
  if (is.null(n) && any(x$n > 0L)) n <- unique(x$n[x$n > 0L])
  n <- plot_subset(n, "n", x$n)

  fmt <- function(v) {
    if (value == "score") as.character(v) else
      formatC(v, format = "f", digits = as.integer(digits))
  }
  keep <- x$n %in% n
  shown <- x[[value]][keep]
  admissible <- x$admissible[keep]
  shown[!admissible] <- NA
  joint <- !is.null(x$n_tox_resp)
  panel <- paste(x$n[keep], "patients")
  if (joint) {
    panel <- paste0(panel, ", ", x$n_tox_resp[keep], " with both")
    order_panels <- order(x$n[keep], x$n_tox_resp[keep])
  } else {
    order_panels <- order(x$n[keep])
  }
  cells <- data.frame(
    n = x$n[keep],
    n_tox = x$n_tox[keep],
    n_resp = x$n_resp[keep],
    panel = factor(panel, levels = unique(panel[order_panels])),
    shade = shown,
    label = ifelse(admissible, fmt(shown), "E"),
    stringsAsFactors = FALSE
  )

  untried <- which(x$n == 0L)
  caption <- c(
    if (any(!admissible)) "E = the dose is inadmissible.",
    if (length(untried) == 1L && !(0L %in% n)) {
      paste0("A dose without patients has the ", value, " ",
             fmt(x[[value]][untried]), ".")
    }
  )
  caption <- if (length(caption) > 0L) paste(caption, collapse = " ") else NULL
  subtitle <- if (joint) {
    "Panels by the number of patients with both a DLT and a response"
  } else {
    NULL
  }

  plot_count_heatmap(
    cells, text_size, colors,
    title = if (value == "score") "Desirability score" else "Desirability",
    scales = if (joint) "fixed" else "free",
    subtitle = subtitle, caption = caption
  )
}
