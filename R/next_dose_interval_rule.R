#' Compare a Rate with the Boundaries of an Interval Design in Words
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort.
#'
#' @param rate
#'   Numeric scalar. DLT rate at the current dose.
#'
#' @param category
#'   Integer scalar. -1 for a de-escalation, 0 for a stay and 1 for an
#'   escalation.
#'
#' @param lower,upper
#'   Numeric scalars. The boundaries for the escalation and for the
#'   de-escalation.
#'
#' @param names
#'   Character vector of length two. Names of the boundaries.
#'
#' @param current
#'   Character scalar. Name of the current dose.
#'
#' @param open_upper
#'   Logical scalar. Whether a rate equal to \code{upper} stays.
#'
#' @return
#'   A character scalar, without a period.
#'
#' @keywords internal
#' @noRd
next_dose_interval_rule <- function(rate, category, lower, upper, names,
                                    current, open_upper = TRUE) {
  low <- paste0(names[1L], " = ", dose_next_number(lower))
  high <- paste0(names[2L], " = ", dose_next_number(upper))
  where <- if (category > 0) {
    paste("at most", low)
  } else if (category < 0) {
    paste(if (open_upper) "above" else "at least", high)
  } else {
    paste("between", low, "and", high)
  }
  paste0("The DLT rate at ", current, " is ", dose_next_number(rate), ", ",
         where)
}
