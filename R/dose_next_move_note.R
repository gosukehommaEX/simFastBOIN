#' Explain Why the Next Dose Is Not the One of the Rule
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort of
#'   a trial of one drug.
#'
#' @param rule
#'   Integer scalar. Dose that the decision rule calls for, from 0 (below the
#'   lowest dose) to one more than the number of doses.
#'
#' @param next_dose
#'   Integer scalar. Dose of the next cohort, \code{NA} when the trial stops.
#'
#' @param current
#'   Integer scalar. Dose of the last cohort.
#'
#' @param excluded
#'   Logical vector. Whether each dose is excluded.
#'
#' @return
#'   A character scalar, \code{NA} when the dose is the one of the rule.
#'
#' @keywords internal
#' @noRd
dose_next_move_note <- function(rule, next_dose, current, excluded) {
  if (is.na(next_dose) || is.na(rule) || rule == next_dose) {
    return(NA_character_)
  }
  n_doses <- length(excluded)
  itself <- if (excluded[next_dose]) ", although it is excluded itself."
  if (rule < 1L) {
    return("There is no lower dose, so the lowest dose is given again.")
  }
  if (rule > n_doses) {
    if (next_dose == n_doses) {
      return(paste0("There is no higher dose, so the highest dose is given ",
                    "again", if (is.null(itself)) "." else itself))
    }
    return(paste0("There is no higher dose, and dose ", n_doses, " is ",
                  "excluded, so the next cohort is treated at dose ",
                  next_dose, "."))
  }
  if (rule > current && next_dose == current) {
    return(paste0("No higher dose is admissible, so the next cohort is ",
                  "treated at dose ", next_dose,
                  if (is.null(itself)) "." else itself))
  }
  if (rule > current && next_dose < current) {
    return(paste0("The current dose and every higher one are excluded, so ",
                  "the next cohort is treated at dose ", next_dose, "."))
  }
  paste0("Dose ", rule, " is excluded, so the next cohort is treated at dose ",
         next_dose, ".")
}
