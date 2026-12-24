#' Decision Codes of the iBOIN-ET Design
#'
#' @description
#'   Internal helper. Turn the integer boundaries of
#'   \code{\link{iboin_et_boundary}} into the table of decisions read by the
#'   simulation engine, one block per dose in the layout of
#'   \code{boin_et_decision_codes()}.
#'
#' @param bound An object of class \code{iboin_et_boundary}.
#'
#' @return Integer array, responses by DLTs by patients by doses, holding 0
#'   (escalate), 1 (stay), 2 (de-escalate) or 3 (choose among the
#'   neighboring doses).
#'
#' @noRd
iboin_et_decision_codes <- function(bound) {
  max_n <- length(bound$n)
  n_doses <- length(bound$skeleton)
  w <- max_n + 1L
  x <- rep(0:max_n, times = w)
  y <- rep(0:max_n, each = w)

  code <- array(3L, dim = c(w, w, max_n, n_doses))
  for (j in seq_len(n_doses)) {
    for (n in seq_len(max_n)) {
      down <- y >= bound$b_deesc[j, n]
      few <- x <= bound$b_resp[j, n]
      block <- rep(3L, w * w)
      block[y <= bound$b_esc[j, n] & few] <- 0L
      block[!few] <- 1L
      block[down] <- 2L
      code[, , n, j] <- block
    }
  }
  code
}
