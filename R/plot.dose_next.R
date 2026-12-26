#' Plot the Dose for the Next Cohort of a Trial
#'
#' @description
#'   Draw the doses, or the dose combinations, of a running trial with their
#'   data, the current dose, the dose of the next cohort, the dose for a
#'   backfill patient and the doses excluded, as returned by the functions
#'   listed in \code{\link{print.dose_next}}.
#'
#' @param x
#'   An object of class \code{dose_next}.
#'
#' @param text_size
#'   Numeric scalar. Multiplier applied to every text size in the figure. Use a
#'   larger value when the figure is exported at high resolution. Defaults to 1.
#'
#' @param colors
#'   Named character vector of six colors, with names \code{"Next"},
#'   \code{"Current"}, \code{"Backfill"}, \code{"Excluded"}, \code{"Treated"}
#'   and \code{"Not treated"}. Defaults to the palette of
#'   \code{\link{plot.comb_boin_next}}, with yellow for the backfill dose.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   A \pkg{ggplot2} object, which can be printed, saved with
#'   \code{ggplot2::ggsave()} or extended with further layers.
#'
#' @details
#'   Each cell shows the number of patients with a DLT and the number treated,
#'   for the designs with a response also the number of responses and the number
#'   treated, and the status of the dose in words, so the figure does not rely
#'   on color alone. With graded outcomes the totals of the scores take
#'   the place of the numbers of events. For two drugs the levels of drug
#'   A run up the vertical axis and those of drug B along the horizontal axis.
#'
#'   Requires the \pkg{ggplot2} package, which is only suggested by
#'   \pkg{simFastBOIN} rather than required.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 50, 60, 70),
#'   tox_time  = c(NA, NA, NA, NA, 75, NA),
#'   resp_time = c(NA, 30, NA, 65, 80, NA)
#' )
#' x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
#'                      patients = patients, time = 101, n_doses = 5,
#'                      window = 30)
#' plot(x)
#'
#' @seealso \code{\link{print.dose_next}}
#'
#' @export
plot.dose_next <- function(x, text_size = 1, colors = NULL, ...) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is needed to plot the decision", call. = FALSE)
  }
  if (!is.numeric(text_size) || length(text_size) != 1L ||
      !is.finite(text_size) || text_size <= 0) {
    stop("'text_size' must be a single positive number", call. = FALSE)
  }
  levels_status <- c("Next", "Current", "Backfill", "Excluded", "Treated",
                     "Not treated")
  if (is.null(colors)) {
    colors <- c(Next = "#0CA30C", Current = "#2A78D6", Backfill = "#F2C037",
                Excluded = "#D03B3B", Treated = "#D9D9D9",
                "Not treated" = "#FFFFFF")
  }
  if (!is.character(colors) || !all(levels_status %in% names(colors))) {
    stop("'colors' must be a character vector named 'Next', 'Current', ",
         "'Backfill', 'Excluded', 'Treated' and 'Not treated'",
         call. = FALSE)
  }
  colors <- colors[levels_status]

  cells <- x$doses
  has <- function(word) grepl(word, cells$status, fixed = TRUE)
  status <- ifelse(cells$n_pts > 0, "Treated", "Not treated")
  status[cells$excluded] <- "Excluded"
  status[has("current")] <- "Current"
  status[has("backfill")] <- "Backfill"
  status[has("next")] <- "Next"
  cells$fill_group <- factor(status, levels = levels_status)

  scored <- "tox_score" %in% names(cells)
  part <- function(events) {
    ifelse(cells$n_pts > 0,
           paste0(format(round(events, 2), trim = TRUE, drop0trailing = TRUE),
                  "/", cells$n_pts), "-")
  }
  count <- part(if (scored) cells$tox_score else cells$n_tox)
  has_resp <- any(c("n_resp", "resp_score") %in% names(cells))
  if (has_resp) {
    resp <- part(if (scored) cells$resp_score else cells$n_resp)
    treated <- cells$n_pts > 0
    count[treated] <- paste0(count[treated], "\n", resp[treated])
  }
  word <- ifelse(cells$status %in% c("treated", "not treated"), "",
                 paste0("\n", gsub(", ", "\n", cells$status, fixed = TRUE)))
  cells$label <- paste0(count, word)
  cells$text_colour <- ifelse(status %in% c("Next", "Current", "Excluded"),
                              "white", "black")
  if (is.null(x$dims)) {
    cells$dose_b <- cells$dose
    cells$dose_a <- 1
  }

  what <- paste(if (scored) "Toxicity score" else "DLTs",
                "/ patients treated")
  if (has_resp) {
    what <- paste0("First line: ", what, "\nSecond line: ",
                   if (scored) "efficacy score" else "responses",
                   " / patients treated")
  }
  title <- dose_next_sentence(x, short = TRUE)
  substr(title, 1L, 1L) <- toupper(substr(title, 1L, 1L))
  out <- ggplot2::ggplot(
    cells,
    ggplot2::aes(x = dose_b, y = dose_a, fill = fill_group)
  ) +
    ggplot2::geom_tile(colour = "black", linewidth = 0.4, show.legend = TRUE) +
    ggplot2::geom_text(
      ggplot2::aes(label = label, colour = text_colour),
      size = 3.6 * text_size, lineheight = 0.9
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(values = colors, limits = levels_status,
                               labels = tolower, drop = FALSE, name = NULL) +
    ggplot2::labs(title = title, subtitle = what) +
    ggplot2::coord_equal() +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(size = 13 * text_size, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10 * text_size),
      axis.text = ggplot2::element_text(size = 11 * text_size),
      axis.title = ggplot2::element_text(size = 12 * text_size, face = "bold"),
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 10 * text_size),
      panel.grid = ggplot2::element_blank()
    )
  if (is.null(x$dims)) {
    return(out +
             ggplot2::scale_x_continuous(breaks = cells$dose,
                                         expand = c(0, 0)) +
             ggplot2::scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
             ggplot2::labs(x = "Dose level", y = NULL))
  }
  out +
    ggplot2::scale_x_continuous(breaks = seq_len(x$dims[2L]),
                                labels = paste0("B", seq_len(x$dims[2L])),
                                expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = seq_len(x$dims[1L]),
                                labels = paste0("A", seq_len(x$dims[1L])),
                                expand = c(0, 0)) +
    ggplot2::labs(x = "Dose level of drug B", y = "Dose level of drug A")
}
