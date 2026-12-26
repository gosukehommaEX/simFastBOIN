#' Plot the Next Subtrial of a BOIN-MC Trial
#'
#' @description
#'   Draw the dose matrix of \code{\link{boin_mc_next_subtrial}}: the data of
#'   the finished subtrials and the combinations of the next one, numbered in
#'   the order of escalation, as in Figure 1 of Takeda and Kojima (2026).
#'
#' @param x An object of class \code{boin_mc_next_subtrial} from
#'   \code{\link{boin_mc_next_subtrial}}.
#'
#' @param text_size Numeric scalar. Multiplier of the text sizes. Defaults to
#'   1.
#'
#' @param colors
#'   Character vector of fill colors named \code{"Start"}, \code{"Next"},
#'   \code{"Treated"} and \code{"Not treated"}, or \code{NULL} for the
#'   defaults.
#'
#' @param ... Not used.
#'
#' @return A \code{ggplot2} object.
#'
#' @references
#'   Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design for
#'   monotherapy and combination therapy. Statistical Methods in Medical
#'   Research, 35(12), 2597-2614. \doi{10.1177/09622802261488216}
#'
#' @examples
#' n_pts <- cbind(c(3, 6, 12, 9), 0, 0)
#' n_tox <- cbind(c(0, 0, 1, 3), 0, 0)
#' n_resp <- cbind(c(0, 1, 6, 4), 0, 0)
#' nxt <- boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
#'                              target_resp = 0.25)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(nxt)
#' }
#'
#' @seealso \code{\link{boin_mc_next_subtrial}}
#'
#' @export
plot.boin_mc_next_subtrial <- function(x, text_size = 1, colors = NULL, ...) {

  colors <- plot_setup(text_size, colors, c(
    Start = "#0B7A0B", Next = "#8FD18F", Treated = "#D9D9D9",
    "Not treated" = "#FFFFFF"
  ))
  n_rows <- nrow(x$n_pts)
  n_cols <- ncol(x$n_pts)
  cells <- data.frame(
    dose_a = rep(seq_len(n_rows), times = n_cols),
    dose_b = rep(seq_len(n_cols) - 1L, each = n_rows)
  )
  order_next <- match(paste(cells$dose_a, cells$dose_b),
                      paste(x$subtrial$dose_a, x$subtrial$dose_b))
  treated <- as.vector(x$n_pts) > 0L
  status <- ifelse(treated, "Treated", "Not treated")
  status[!is.na(order_next)] <- "Next"
  status[order_next %in% 1L] <- "Start"
  cells$status <- factor(status, levels = names(colors))
  cells$label <- ifelse(
    treated,
    paste0(x$n_tox, " DLT\n", x$n_resp, " resp.\nn = ", x$n_pts),
    ifelse(is.na(order_next), "", order_next)
  )
  cells$text_colour <- ifelse(cells$status == "Start", "white", "black")

  caption <- if (x$status == "next") {
    "The numbers give the order of escalation in the next subtrial."
  }
  ggplot2::ggplot(cells, ggplot2::aes(x = dose_b, y = dose_a, fill = status)) +
    # show.legend = TRUE keeps the legend keys of levels absent from the
    # figure, which ggplot2 3.5.0 and later otherwise leave blank.
    ggplot2::geom_tile(colour = "black", linewidth = 0.4, show.legend = TRUE) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = text_colour),
                       size = 3.4 * text_size, lineheight = 0.95) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(values = colors, limits = names(colors),
                               drop = FALSE, name = NULL) +
    ggplot2::scale_x_continuous(
      breaks = seq_len(n_cols) - 1L, expand = c(0, 0),
      labels = c("B0 (A alone)", paste0("B", seq_len(n_cols - 1L)))
    ) +
    ggplot2::scale_y_continuous(breaks = seq_len(n_rows), expand = c(0, 0),
                                labels = paste0("A", seq_len(n_rows))) +
    ggplot2::labs(x = "Dose level of drug B", y = "Dose level of drug A",
                  title = boin_mc_next_title(x), caption = caption) +
    plot_panel_theme(text_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 12 * text_size, face = "bold")
    )
}
