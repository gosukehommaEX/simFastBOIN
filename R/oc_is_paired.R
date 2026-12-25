#' Whether the Trials of Two Results Are Paired
#'
#' @description
#'   Internal helper of \code{\link{oc_difference}}.
#'
#' @param x,y Two results of simulation functions for one scenario.
#' @param design Character vector with the names of the two designs.
#'
#' @return \code{TRUE} when both results were simulated with
#'   \code{paired = TRUE} and the same seed, \code{FALSE} when they are
#'   independent. Stops when they are neither, or when the paired results have
#'   different numbers of trials.
#'
#' @noRd
oc_is_paired <- function(x, y, design) {
  if (inherits(x, "oc_3p3") || inherits(y, "oc_3p3")) return(FALSE)
  seeds <- list(x$settings[["seed"]], y$settings[["seed"]])
  if (is.null(seeds[[1L]]) || is.null(seeds[[2L]]) ||
      seeds[[1L]] != seeds[[2L]]) {
    return(FALSE)
  }
  if (!isTRUE(x$settings[["paired"]]) || !isTRUE(y$settings[["paired"]])) {
    stop("designs '", design[1L], "' and '", design[2L], "' have the same ",
         "seed but are not paired; simulate both with paired = TRUE, or ",
         "with different seeds", call. = FALSE)
  }
  if (x$n_trials != y$n_trials) {
    stop("designs '", design[1L], "' and '", design[2L], "' are paired and ",
         "must have the same number of trials", call. = FALSE)
  }
  TRUE
}
