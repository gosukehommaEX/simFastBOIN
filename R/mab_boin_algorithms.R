#' Algorithms of MAB-BOIN
#'
#' @description
#'   Names of the algorithms that choose the backfill dose, in the order of
#'   the codes of the C++ engine from 0; named by the words used in print.
#'   Internal.
#'
#' @return A named character vector of length three.
#'
#' @noRd
mab_boin_algorithms <- function() {
  c("epsilon-greedy" = "epsilon_greedy", "upper confidence bound" = "ucb",
    "Thompson sampling" = "thompson")
}
