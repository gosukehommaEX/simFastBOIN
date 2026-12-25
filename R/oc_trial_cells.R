#' Selection and Patients of Every Trial
#'
#' @description
#'   Internal helper of \code{\link{oc_difference}}. Read from the trial level
#'   data of a design result which dose each trial selected and how many
#'   patients it treated at each dose.
#'
#' @param x The result of a simulation function with \code{keep_trials = TRUE}
#'   for a single scenario.
#' @param design Character scalar, the name of the design in the messages.
#'
#' @return A list with \code{selected}, the index of the dose selected in each
#'   trial, \code{NA} for none, \code{n_pts}, a matrix with one row per trial
#'   and one column per dose, and \code{duration}, a vector or \code{NULL}.
#'   The combinations of two drugs are indexed column by column.
#'
#' @noRd
oc_trial_cells <- function(x, design) {
  trials <- x[["trials"]]
  if (is.null(trials)) {
    stop("design '", design, "' has no trial level data; simulate it with ",
         "keep_trials = TRUE", call. = FALSE)
  }

  dims <- dim(x[["sel_percent"]])
  cell <- function(a, b, first_b = 1L) {
    as.integer(a) + dims[1L] * (as.integer(b) - first_b)
  }
  if (inherits(x, "bard_oc")) {
    selected <- if (x$settings$obd_rule == "margin") trials$obd_margin else
      trials$obd_utility
  } else if (!is.null(trials[["obd_a"]])) {
    # BOIN-MC: the first column of the doses is drug A alone, level 0 of B.
    selected <- cell(trials$obd_a, trials$obd_b, 0L)
  } else if (!is.null(trials[["mtd_a"]])) {
    selected <- cell(trials$mtd_a, trials$mtd_b)
  } else if (!is.null(trials[["obd"]])) {
    selected <- trials$obd
  } else if (is.matrix(x[["obd"]])) {
    selected <- cell(x$obd[, 1L], x$obd[, 2L])
  } else if (!is.null(x[["obd"]])) {
    selected <- x$obd
  } else {
    selected <- trials$mtd
  }

  n_pts <- if (is.null(trials[["n_stage2"]])) {
    trials$n_pts
  } else {
    trials$n_stage1 + trials$n_stage2
  }
  list(selected = as.integer(selected),
       n_pts = matrix(as.numeric(n_pts), nrow = length(selected)),
       duration = trials[["duration"]])
}
