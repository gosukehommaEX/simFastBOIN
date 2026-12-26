#' Check the Doses and Cohorts of the Patients of a Trial
#'
#' @description
#'   Internal helper of \code{next_dose_patients()} and
#'   \code{\link{pkboin12_next}}.
#'
#' @param patients
#'   Data frame with the columns \code{dose}, or \code{dose_a} and
#'   \code{dose_b}, and \code{cohort}.
#'
#' @param dims
#'   Integer vector. Number of doses, or the numbers of levels of two drugs.
#'
#' @param columns
#'   Character vector. Numeric columns without missing values that the design
#'   needs.
#'
#' @param backfill
#'   Logical scalar. Whether \code{cohort} can be \code{NA}, for a backfilled
#'   patient.
#'
#' @param time
#'   Numeric scalar or \code{NULL}. The patients who enter after this time are
#'   left out.
#'
#' @return
#'   A list with \code{row}, the rows of \code{patients} in the order of
#'   arrival, and for these rows \code{dose} (0-based, by column for two
#'   drugs), \code{cohort} (0 for a backfilled patient) and \code{columns}.
#'
#' @keywords internal
#' @noRd
next_dose_cohorts <- function(patients, dims, columns = character(0),
                              backfill = FALSE, time = NULL) {

  if (!is.data.frame(patients) || nrow(patients) == 0L) {
    stop("'patients' must be a data frame with one row per patient",
         call. = FALSE)
  }
  dose_columns <- if (length(dims) == 1L) "dose" else c("dose_a", "dose_b")
  for (nm in c(dose_columns, "cohort", columns)) {
    if (!nm %in% names(patients)) {
      stop("'patients' must have a column '", nm, "'", call. = FALSE)
    }
    value <- patients[[nm]]
    if (nm == "cohort" && backfill) value <- value[!is.na(value)]
    if (!is.numeric(value) || any(!is.finite(value))) {
      stop("the column '", nm, "' of 'patients' must hold numbers",
           if (nm == "cohort" && backfill) {
             ", or NA for a backfilled patient"
           }, call. = FALSE)
    }
    if (nm == "pk" && any(value <= 0)) {
      stop("the column 'pk' of 'patients' must hold positive numbers",
           call. = FALSE)
    }
  }
  dose <- 0
  for (k in seq_along(dims)) {
    level <- patients[[dose_columns[k]]]
    if (any(level != round(level)) || any(level < 1) || any(level > dims[k])) {
      stop("the column '", dose_columns[k], "' of 'patients' must hold dose ",
           "levels from 1 to ", dims[k], call. = FALSE)
    }
    dose <- dose + (level - 1) * c(1, dims[1L])[k]
  }
  row <- if ("enter" %in% columns) {
    order(patients$enter)
  } else {
    order(patients$cohort)
  }
  if (!is.null(time)) row <- row[patients$enter[row] <= time]
  if (length(row) == 0L) {
    stop("no patient of 'patients' has entered the trial by 'time'",
         call. = FALSE)
  }
  cohort <- patients$cohort[row]
  dose <- dose[row]
  given <- cohort[!is.na(cohort)]
  if (is.na(cohort[1L]) || given[1L] != 1 || any(!diff(given) %in% c(0, 1))) {
    stop("the column 'cohort' of 'patients' must number the cohorts 1, 2, ... ",
         "in the order of their entry", call. = FALSE)
  }
  if (any(tapply(dose[!is.na(cohort)], given,
                 function(d) length(unique(d))) > 1L)) {
    stop("the patients of a cohort must have the same dose", call. = FALSE)
  }
  cohort[is.na(cohort)] <- 0
  out <- list(row = row, dose = as.integer(dose), cohort = as.integer(cohort))
  for (nm in columns) out[[nm]] <- as.numeric(patients[[nm]][row])
  out
}
