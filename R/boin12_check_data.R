#' Check the Final Data of BOIN12 Trials
#'
#' @description
#'   Internal helper of \code{\link{boin12_select_obd}} and
#'   \code{\link{pkboin12_select_obd}}. Turn the counts into integer matrices
#'   with one row per trial and check that they are consistent.
#'
#' @param n_pts,n_tox,n_resp,n_tox_resp,psi00,psi11,early_stop
#'   See \code{\link{boin12_select_obd}}.
#'
#' @return A list with \code{n_pts}, \code{n_tox}, \code{n_resp},
#'   \code{n_tox_resp} and \code{early_stop}.
#'
#' @noRd
boin12_check_data <- function(n_pts, n_tox, n_resp, n_tox_resp, psi00, psi11,
                              early_stop) {
  n_pts <- as_count_matrix(n_pts, "n_pts")
  n_tox <- as_count_matrix(n_tox, "n_tox")
  n_resp <- as_count_matrix(n_resp, "n_resp")
  if (is.null(n_tox_resp)) {
    if (abs(psi00 + psi11 - 100) > 1e-9) {
      stop("'n_tox_resp' is needed unless psi00 + psi11 is 100",
           call. = FALSE)
    }
    n_tox_resp <- n_pts
    n_tox_resp[] <- pmax(0L, n_tox + n_resp - n_pts)
  }
  n_tox_resp <- as_count_matrix(n_tox_resp, "n_tox_resp")
  if (!identical(dim(n_pts), dim(n_tox)) ||
      !identical(dim(n_pts), dim(n_resp)) ||
      !identical(dim(n_pts), dim(n_tox_resp))) {
    stop("'n_pts', 'n_tox', 'n_resp' and 'n_tox_resp' must have the same ",
         "dimensions", call. = FALSE)
  }
  if (any(n_tox > n_pts) || any(n_resp > n_pts) ||
      any(n_tox_resp > pmin(n_tox, n_resp)) ||
      any(n_resp - n_tox_resp > n_pts - n_tox)) {
    stop("the counts are not consistent: 'n_tox' and 'n_resp' must not ",
         "exceed 'n_pts', and 'n_tox_resp' must fit both", call. = FALSE)
  }
  if (any(rowSums(n_pts) == 0L)) {
    stop("every trial must have treated at least one patient", call. = FALSE)
  }
  n_trials <- nrow(n_pts)
  if (is.null(early_stop)) early_stop <- rep(FALSE, n_trials)
  if (!is.logical(early_stop) || length(early_stop) != n_trials ||
      anyNA(early_stop)) {
    stop("'early_stop' must be TRUE or FALSE for every trial", call. = FALSE)
  }
  list(n_pts = n_pts, n_tox = n_tox, n_resp = n_resp,
       n_tox_resp = n_tox_resp, early_stop = early_stop)
}
