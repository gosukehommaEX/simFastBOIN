#' Say Why MAB-BOIN Chooses a Backfill Dose
#'
#' @description
#'   Internal helper of \code{\link{mab_boin_next}}.
#'
#' @param res
#'   List returned by the engine.
#'
#' @param algorithm,safe_range
#'   Character scalars. Settings of the design.
#'
#' @param compared
#'   Character scalar. The DLT rate at the current dose compared with the
#'   boundaries.
#'
#' @param values
#'   Data frame with the candidate doses and their values, or \code{NULL}.
#'
#' @return
#'   A character scalar.
#'
#' @keywords internal
#' @noRd
mab_boin_backfill_reason <- function(res, algorithm, safe_range, compared,
                                     values) {
  safe <- if (res$safe_top == 0L) {
    "no dose is in the safe range"
  } else {
    paste("the safe range is", dose_next_series(seq_len(res$safe_top)))
  }
  text <- if (safe_range == "interim") {
    paste0(compared, ", so ", safe, ".")
  } else {
    paste0("With the doses below the current one, ", safe, ".")
  }
  if (res$safe_top == 0L) return(text)
  if (res$no_response_yet) {
    return(paste(text, "No response has been observed at these doses yet."))
  }
  if (res$backfill < 0L) {
    return(paste(text, "None of these doses has patients, is not excluded and",
                 "has fewer patients than 'n_earlystop'."))
  }
  if (nrow(values) == 1L) {
    return(paste0(text, " Only dose ", values$dose, " is a candidate."))
  }
  what <- c(
    epsilon_greedy = "posterior mean of the response rate",
    ucb = "upper confidence bound",
    thompson = "draw from the posterior distribution of the response rate"
  )[[algorithm]]
  paste0(text, " Of the candidates, ", dose_next_series(values$dose), ", dose ",
         res$backfill + 1L, " has the highest ", what, ".")
}
