#' Print the Next Subtrial of a BOIN-MC Trial
#'
#' @param x An object of class \code{boin_mc_next_subtrial} from
#'   \code{\link{boin_mc_next_subtrial}}.
#'
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' n_pts <- cbind(c(3, 6, 12, 9), 0, 0)
#' n_tox <- cbind(c(0, 0, 1, 3), 0, 0)
#' n_resp <- cbind(c(0, 1, 6, 4), 0, 0)
#' print(boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
#'                             target_resp = 0.25))
#'
#' @seealso \code{\link{boin_mc_next_subtrial}}
#'
#' @export
print.boin_mc_next_subtrial <- function(x, ...) {
  cat(boin_mc_next_title(x), "\n", sep = "")
  if (x$status == "next") {
    cat("  combinations         : ",
        paste0("A", x$subtrial$dose_a, "B", x$subtrial$dose_b,
               collapse = " -> "), "\n", sep = "")
  }
  if (!is.na(x$mono_mtd)) {
    cat("  drug A alone         : MTD A", x$mono_mtd,
        if (!is.na(x$mono_obd)) paste0(", OBD A", x$mono_obd), "\n", sep = "")
  }
  cat("\nDLTs / responses / patients (B0 is drug A alone)\n")
  shown <- ifelse(x$n_pts > 0L,
                  paste0(x$n_tox, "/", x$n_resp, "/", x$n_pts), "-")
  dim(shown) <- dim(x$n_pts)
  dimnames(shown) <- dimnames(x$n_pts)
  print(shown, quote = FALSE, right = TRUE)
  invisible(x)
}
