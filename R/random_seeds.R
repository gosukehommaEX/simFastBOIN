#' Seeds Derived from a Seed
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}} and of the functions
#'   that generate scenarios. The state of the random number generator is not
#'   changed. The generation of the scenarios uses the first derived seed and
#'   the blocks of trials the seed itself and the derived seeds from the second
#'   one on, so that the same \code{seed} can be used for both.
#'
#' @param seed Integer scalar.
#' @param n Number of seeds.
#'
#' @return Integer vector of length \code{n}; the first elements do not depend
#'   on \code{n}.
#'
#' @noRd
random_seeds <- function(seed, n) {
  old_seed <- get_random_seed()
  on.exit(restore_random_seed(old_seed), add = TRUE)
  set.seed(seed)
  floor(stats::runif(n) * .Machine$integer.max)
}
