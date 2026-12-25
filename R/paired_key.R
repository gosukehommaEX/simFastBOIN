#' Key of the Latent Variables of a Paired Simulation
#'
#' @description
#'   Draw the key from which the engines derive the latent variables of every
#'   patient when \code{paired = TRUE}. Internal.
#'
#' @param paired
#'   Logical scalar, the argument of the simulating functions.
#'
#' @return
#'   A whole number of at least 0 when \code{paired} is \code{TRUE}, and -1
#'   otherwise, which makes the engines use the random numbers of R.
#'
#' @details
#'   It is called right after \code{set.seed()}, so that two designs with the
#'   same seed get the same key. Without pairing no random number is drawn.
#'
#' @keywords internal
#' @noRd
paired_key <- function(paired) {
  check_flag(paired, "paired")
  if (paired) floor(stats::runif(1L) * 2147483647) else -1
}
