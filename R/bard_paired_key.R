#' Key of the Latent Variables of the Second Stage of BARD
#'
#' @description
#'   The key of \code{paired_key()} for the second stage, which is the one of
#'   the first stage when a seed is given. Internal.
#'
#' @param paired
#'   Logical scalar, see \code{\link{sim_bard}}.
#'
#' @param seed
#'   Integer scalar or \code{NULL}, the seed of the simulation.
#'
#' @return
#'   The value of \code{paired_key()}. The state of the random number
#'   generator is restored when a seed is given.
#'
#' @keywords internal
#' @noRd
bard_paired_key <- function(paired, seed) {
  if (paired && !is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  paired_key(paired)
}
