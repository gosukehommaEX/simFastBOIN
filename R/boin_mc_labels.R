#' Names of the Levels and of the Reasons of the BOIN-MC Design
#'
#' @description
#'   The levels of drug B are numbered from 0, which stands for drug A alone,
#'   as in Takeda and Kojima (2026). Internal.
#'
#' @param n_rows,n_cols
#'   Integer scalars. Numbers of levels of drug A, and of drug B including
#'   level 0.
#'
#' @return
#'   A list with \code{dimnames}, the names of the rows and the columns of a
#'   dose matrix, and \code{stop_reasons}, the reasons for the end of a trial
#'   in the order of the codes of the engine.
#'
#' @noRd
boin_mc_labels <- function(n_rows, n_cols) {
  list(
    dimnames = list(paste0("A", seq_len(n_rows)),
                    paste0("B", seq_len(n_cols) - 1L)),
    stop_reasons = c("no_monotherapy_obd", "combinations_excluded",
                     "completed")
  )
}
