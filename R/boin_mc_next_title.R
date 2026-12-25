#' Sentence on the Next Subtrial of a BOIN-MC Trial
#'
#' @param x A \code{boin_mc_next_subtrial} object.
#'
#' @return Character scalar, used by the print and plot methods.
#'
#' @noRd
boin_mc_next_title <- function(x) {
  if (x$status == "next") {
    first <- x$subtrial[1L, ]
    last <- x$subtrial[nrow(x$subtrial), ]
    name <- function(z) paste0("A", z$dose_a, "B", z$dose_b)
    return(paste0("Next subtrial (step ", x$step, "): from ", name(first),
                  if (nrow(x$subtrial) > 1L) paste0(" to ", name(last))))
  }
  switch(
    x$stop_reason,
    no_monotherapy_obd = "End of the trial: no OBD of drug A alone",
    combinations_excluded = "End of the trial: all combinations excluded",
    completed = "All subtrials are finished: select the OBD"
  )
}
