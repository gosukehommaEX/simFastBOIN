#' Build an Object of Class dose_next
#'
#' @description
#'   Internal helper of the functions that give the dose of the next cohort,
#'   such as \code{\link{bf_boin_et_next}}: names the decision and assembles
#'   the object that \code{\link{print.dose_next}} and
#'   \code{\link{plot.dose_next}} show.
#'
#' @param design
#'   Character scalar. Name of the design.
#'
#' @param rules
#'   Named character vector. Target and boundaries, as shown by the print
#'   method.
#'
#' @param current
#'   Integer scalar. Index of the dose of the last cohort.
#'
#' @param next_dose
#'   Integer vector. Indices of the doses that can be next, empty when the
#'   trial stops or waits.
#'
#' @param doses
#'   Data frame with one row per dose: \code{n_pts}, the data and estimates of
#'   the design and the logical column \code{excluded}.
#'
#' @param reason
#'   Character scalar. Why the decision is taken.
#'
#' @param note
#'   Character vector. Further remarks, missing values being dropped.
#'
#' @param waiting
#'   Logical scalar. Whether the design waits for more data.
#'
#' @param stop_reason
#'   Character scalar, \code{NA} when the trial goes on.
#'
#' @param backfill
#'   \code{NULL}, or a list with the components \code{dose}, \code{values} and
#'   \code{reason}.
#'
#' @param new_subtrial
#'   Logical scalar. Whether the next cohort starts another subtrial.
#'
#' @param second_stage
#'   Logical scalar. Whether \code{next_dose} holds the doses of a second
#'   stage.
#'
#' @param dims
#'   \code{NULL} for one drug, or the numbers of dose levels of the two drugs.
#'
#' @param settings
#'   List of the arguments of the design.
#'
#' @return
#'   An object of class \code{dose_next}.
#'
#' @keywords internal
#' @noRd
dose_next_object <- function(design, rules, current, next_dose, doses, reason,
                             note = NA_character_, waiting = FALSE,
                             stop_reason = NA_character_, backfill = NULL,
                             new_subtrial = FALSE, second_stage = FALSE,
                             dims = NULL,
                             settings = list()) {

  next_dose <- sort(unique(next_dose[!is.na(next_dose)]))
  if (waiting) {
    decision <- "wait"
    next_dose <- integer(0)
    stop_reason <- NA_character_
  } else if (length(next_dose) == 0L) {
    decision <- "stop"
  } else if (new_subtrial) {
    decision <- "new subtrial"
  } else if (second_stage) {
    decision <- "second stage"
  } else {
    level <- function(cell) {
      if (is.null(dims)) return(cell)
      (cell - 1L) %% dims[1L] + (cell - 1L) %/% dims[1L]
    }
    step <- sign(level(next_dose) - level(current))
    words <- ifelse(next_dose == current, "stay",
                    c("de-escalate", "move", "escalate")[step + 2L])
    decision <- paste(unique(words), collapse = " or ")
  }
  if (decision != "stop") stop_reason <- NA_character_

  is_backfill <- !is.null(backfill) && !is.na(backfill$dose)
  status <- ifelse(doses$n_pts > 0, "treated", "not treated")
  status[doses$excluded] <- "excluded"
  if (is_backfill) status[backfill$dose] <- "backfill"
  status[current] <- if (is_backfill && backfill$dose == current) {
    "current, backfill"
  } else if (doses$excluded[current]) {
    "current, excluded"
  } else {
    "current"
  }
  status[next_dose] <- ifelse(next_dose == current, "current, next", "next")
  n_doses <- nrow(doses)
  index <- if (is.null(dims)) {
    data.frame(dose = seq_len(n_doses))
  } else {
    data.frame(dose_a = rep(seq_len(dims[1L]), times = dims[2L]),
               dose_b = rep(seq_len(dims[2L]), each = dims[1L]))
  }
  doses <- cbind(index, doses, status = status, stringsAsFactors = FALSE)

  # A combination is given by its two levels.
  as_dose <- function(cell) {
    if (is.null(dims)) return(as.integer(cell))
    out <- cbind(dose_a = (cell - 1L) %% dims[1L] + 1L,
                 dose_b = (cell - 1L) %/% dims[1L] + 1L)
    storage.mode(out) <- "integer"
    out
  }
  structure(
    list(
      design = design,
      decision = decision,
      next_dose = as_dose(next_dose),
      tie = length(next_dose) > 1L && !second_stage,
      stop_reason = stop_reason,
      reason = reason,
      note = note[!is.na(note)],
      backfill = backfill,
      current = if (is.null(dims)) {
        as.integer(current)
      } else {
        as_dose(current)[1L, ]
      },
      doses = doses,
      rules = rules,
      dims = dims,
      settings = settings
    ),
    class = "dose_next"
  )
}
