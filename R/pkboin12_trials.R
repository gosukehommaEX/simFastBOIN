#' Result of the PKBOIN-12 Simulations
#'
#' @description
#'   Internal helper of \code{\link{pkboin12_simulate}} and
#'   \code{\link{tite_pkboin12_simulate}}. Build the \code{boin12_trials}
#'   object from the output of the C++ engine.
#'
#' @param res The output of \code{pkboin12_simulate_cpp()}.
#' @param design Name of the design.
#' @param boundary,settings Components of the result.
#'
#' @return An object of class \code{boin12_trials}.
#'
#' @noRd
pkboin12_trials <- function(res, design, boundary, settings) {
  dose_names <- paste0("DL", seq_along(settings$p_true))
  for (nm in c("n_pts", "n_tox", "n_resp", "n_tox_resp", "pk_mean",
               "pk_excluded")) {
    colnames(res[[nm]]) <- dose_names
  }
  out <- list(
    n_pts = res$n_pts,
    n_tox = res$n_tox,
    n_resp = res$n_resp,
    n_tox_resp = res$n_tox_resp,
    pk_mean = res$pk_mean,
    pk_excluded = res$pk_excluded,
    cohorts_used = res$cohorts_used,
    stop_reason = pkboin12_stop_reasons()[res$stop_code + 1L],
    early_stop = res$stop_code %in% c(0L, 4L),
    design = design,
    boundary = boundary,
    settings = settings
  )
  if (length(res$duration) > 0L) out$duration <- res$duration
  structure(out, class = "boin12_trials")
}
