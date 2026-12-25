#' Check the Counts of BOIN-MC Trials
#'
#' @param n_pts,n_tox,n_resp
#'   Matrices for one trial or arrays for several trials, as in
#'   \code{\link{boin_mc_select_obd}}.
#'
#' @return
#'   A list of the three integer arrays, trial by level of drug A by level of
#'   drug B.
#'
#' @noRd
boin_mc_check_counts <- function(n_pts, n_tox, n_resp) {
  out <- list(
    n_pts = as_comb_count_array(n_pts, "n_pts"),
    n_tox = as_comb_count_array(n_tox, "n_tox"),
    n_resp = as_comb_count_array(n_resp, "n_resp")
  )
  dims <- dim(out$n_pts)
  if (!identical(dims, dim(out$n_tox)) || !identical(dims, dim(out$n_resp))) {
    stop("'n_pts', 'n_tox' and 'n_resp' must have the same dimensions",
         call. = FALSE)
  }
  if (dims[2L] < 2L || dims[3L] < 2L) {
    stop("the data need at least two levels of drug A, and drug A alone and ",
         "at least one level of drug B", call. = FALSE)
  }
  if (any(out$n_tox > out$n_pts) || any(out$n_resp > out$n_pts)) {
    stop("the counts of DLTs and responses must not exceed the patients at ",
         "any combination", call. = FALSE)
  }
  out
}
