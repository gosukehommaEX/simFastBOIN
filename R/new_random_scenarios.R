#' Assemble a Set of Random Scenarios
#'
#' @param p_true,p_resp Matrices with one row per scenario; \code{p_resp} can
#'   be \code{NULL}.
#' @param mtd,obd Integer vectors of dose levels; \code{obd} can be
#'   \code{NULL}.
#' @param settings List of settings.
#' @param call_expr The call of the user.
#'
#' @return An object of class \code{random_scenarios}.
#'
#' @noRd
new_random_scenarios <- function(p_true, p_resp, mtd, obd, settings,
                                 call_expr) {
  dose_names <- list(NULL, paste0("DL", seq_len(ncol(p_true))))
  dimnames(p_true) <- dose_names
  if (!is.null(p_resp)) dimnames(p_resp) <- dose_names
  structure(
    list(p_true = p_true, p_resp = p_resp, mtd = as.integer(mtd),
         obd = if (is.null(obd)) NULL else as.integer(obd),
         n_scenarios = nrow(p_true), n_doses = ncol(p_true),
         target = settings$target, settings = settings, call = call_expr),
    class = "random_scenarios"
  )
}
