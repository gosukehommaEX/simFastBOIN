#' The Decision of an Object of Class dose_next in Words
#'
#' @description
#'   Internal helper of \code{\link{print.dose_next}} and
#'   \code{\link{plot.dose_next}}.
#'
#' @param x
#'   An object of class \code{dose_next}.
#'
#' @param short
#'   Logical scalar. Leave out the reason of a stop, for the title of a
#'   figure.
#'
#' @return
#'   A character scalar without a period.
#'
#' @keywords internal
#' @noRd
dose_next_sentence <- function(x, short = FALSE) {
  cells <- if (is.null(x$dims)) {
    x$next_dose
  } else {
    x$next_dose[, "dose_a"] + x$dims[1L] * (x$next_dose[, "dose_b"] - 1L)
  }
  targets <- paste(dose_next_label(cells, x$dims), collapse = " or ")
  if (x$decision == "stop") {
    if (x$design == "Two-stage BF-BOIN-ET" &&
        x$stop_reason != "no_admissible_dose") {
      return("end the escalation")
    }
    if (short) return("stop the trial")
    why <- c(
      no_admissible_dose = "every dose is excluded, and none is selected",
      lowest_dose_excluded = paste("the rule calls for a dose below the",
                                   "lowest, which is excluded"),
      top_dose_excluded = paste("the rule calls for a dose above the highest,",
                                "which is excluded"),
      no_lower_admissible_dose = paste("the rule calls for a lower dose, and",
                                       "none is admissible"),
      no_higher_admissible_dose = paste("the rule calls for a higher dose,",
                                        "none is admissible, and the current",
                                        "dose is excluded"),
      n_earlystop = "the number of patients of 'n_earlystop' is reached",
      no_admissible_candidate = "no candidate for the next dose is admissible",
      low_exposure = "the exposure at the highest dose is too low",
      lowest_dose_eliminated = paste("the lowest dose is eliminated, and no",
                                     "dose is selected"),
      lowest_dose_too_toxic = paste("the lowest dose is too toxic, and no",
                                    "dose is selected"),
      first_subtrial_no_mtd = "the first subtrial ends without a candidate MTD",
      later_subtrial_no_mtd = "a later subtrial ends without a candidate MTD",
      completed = "all subtrials are completed",
      max_sample_size = "the maximum number of patients is reached",
      lowest_excluded = "the lowest combination is excluded",
      subtrials_completed = "all subtrials are completed"
    )
    return(paste0("stop the trial: ", why[[x$stop_reason]]))
  }
  switch(
    x$decision,
    wait = "wait before treating the next cohort",
    stay = paste("stay at", targets),
    escalate = paste("escalate to", targets),
    `de-escalate` = paste("de-escalate to", targets),
    move = paste("move to", targets),
    `new subtrial` = paste("start the next subtrial at", targets),
    `second stage` = paste("start the second stage at",
                           dose_next_series(x$next_dose)),
    paste("treat the next cohort at", targets)
  )
}
