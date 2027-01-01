#' True Contours of All Scenarios for the Waterfall Design
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. The true doses of
#'   the waterfall design are those of \code{\link{sim_waterfall}}.
#'
#' @param input Result of \code{random_truth_rows()}.
#' @param target,overdose_cutoff Numeric scalars; the cutoff can be
#'   \code{NULL}, which means the target.
#'
#' @return
#'   As \code{random_truth_cells()}, with the logical matrix \code{contour} of
#'   the true MTDs; \code{correct} holds the doses on the contour, which are
#'   neither below nor above an MTD.
#'
#' @noRd
random_waterfall_cells <- function(input, target, overdose_cutoff) {
  if (is.null(overdose_cutoff)) overdose_cutoff <- target
  check_scalar_prob(overdose_cutoff, "overdose_cutoff")
  p_true <- input$p_true
  dims <- input$dims[[1L]]
  contour <- correct <- matrix(FALSE, nrow(p_true), ncol(p_true))
  for (s in seq_len(nrow(p_true))) {
    of <- waterfall_contour(matrix(p_true[s, ], dims[1L], dims[2L]), target)
    if (nrow(of$true_mtd) == 0L) next
    contour[s, of$true_mtd[, 1L] + dims[1L] * (of$true_mtd[, 2L] - 1L)] <- TRUE
    correct[s, ] <- as.vector(of$at)
  }
  list(correct = correct, over = p_true - overdose_cutoff > 1e-12,
       p_true = p_true, overdose_cutoff = overdose_cutoff, contour = contour)
}
