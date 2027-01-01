#' Check the True Values of All Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. The simulation
#'   functions check the first scenario only.
#'
#' @param rows,dims As in the result of \code{random_truth_rows()}.
#'
#' @return \code{TRUE}, invisibly. Stops at a value that is not allowed, and
#'   warns when the DLT probabilities of a single agent decrease.
#'
#' @noRd
random_check_truth <- function(rows, dims) {
  for (k in seq_along(rows)) {
    x <- rows[[k]]
    name <- names(rows)[k]
    ok <- x >= 0 & (name == "pk_true" | x <= 1)
    decreases <- rep(FALSE, nrow(x))
    if (name == "pk_true" || (name == "p_true" && is.null(dims[[k]]))) {
      decreases <- rowSums(x[, -1L, drop = FALSE] <
                             x[, -ncol(x), drop = FALSE]) > 0
    }
    if (name == "pk_true") {
      ok <- ok & x > 0 & !decreases
    } else if (any(decreases[-1L])) {
      warning("'p_true' decreases with the dose in scenario ",
              which(decreases[-1L])[1L] + 1L, "; the designs assume that ",
              "toxicity increases with dose", call. = FALSE)
    }
    if (name %in% c("p_grade", "p_resp_grade", "p_outcome")) {
      # The probabilities of the categories of a dose add up to 1: columns of
      # the grades, rows of the outcomes.
      cells <- array(x, c(nrow(x), dims[[k]]))
      sums <- apply(cells, c(1L, if (name == "p_outcome") 2L else 3L), sum)
      if (any(abs(sums - 1) > 1e-8)) {
        stop("the probabilities of every dose in '", name, "' must add up ",
             "to 1; see scenario ",
             which(rowSums(abs(sums - 1) > 1e-8) > 0)[1L], call. = FALSE)
      }
    }
    if (!all(ok)) {
      stop("'", name, "' of scenario ", which(rowSums(!ok) > 0)[1L],
           " holds a value that is not allowed", call. = FALSE)
    }
  }
  invisible(TRUE)
}
