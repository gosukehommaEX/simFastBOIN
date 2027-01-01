#' Check Generated Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. Stop when an object
#'   of class \code{random_scenarios} was changed so that its parts no longer
#'   fit together.
#'
#' @param x Object of class \code{random_scenarios}.
#'
#' @return \code{TRUE}, invisibly.
#'
#' @noRd
random_check_scenarios <- function(x) {
  size <- c(x$n_scenarios, x$n_doses)
  is_prob <- function(p) {
    is.numeric(p) && is.matrix(p) && length(size) == 2L &&
      all(dim(p) == size) && all(is.finite(p)) && all(p >= 0 & p <= 1)
  }
  is_level <- function(k) {
    is.numeric(k) && length(k) == size[1L] && all(k %in% seq_len(size[2L]))
  }
  ok <- is_prob(x$p_true) && is_level(x$mtd) &&
    all(x$p_true[, -1L] >= x$p_true[, -size[2L]]) &&
    is.null(x$p_resp) == is.null(x$obd) &&
    (is.null(x$p_resp) || (is_prob(x$p_resp) && is_level(x$obd)))
  if (!ok) {
    stop("the parts of 'scenarios' do not fit together; change scenarios in ",
         "the list from as.list() and give that list with 'truth'",
         call. = FALSE)
  }
  invisible(TRUE)
}
