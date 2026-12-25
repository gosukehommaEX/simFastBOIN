#' Decision Table for the PoP Design
#'
#' @description
#'   Build the lookup table that maps a pair of DLT and patient counts at the
#'   current dose to the decision of the posterior predictive (PoP) design of
#'   Fu, Zhou and Lee (2025).
#'
#' @inheritParams pop_boundary
#'
#' @return
#'   An object of class \code{pop_decision_table}, which is a character matrix
#'   with \code{max_n + 1} rows, labeled by the number of DLTs from 0 to
#'   \code{max_n}, and \code{max_n} columns, labeled by the number of patients
#'   from 1 to \code{max_n}. Entries are \code{"E"} to escalate, \code{"S"} to
#'   stay, \code{"D"} to de-escalate, \code{"EE"} to escalate and exclude the
#'   dose together with all lower doses, and \code{"DE"} to de-escalate and
#'   exclude the dose together with all higher doses. Combinations with more
#'   DLTs than patients are \code{NA}. The object has \code{print} and
#'   \code{plot} methods; subsetting it returns a plain matrix.
#'
#' @details
#'   The table is derived from \code{\link{pop_boundary}} and therefore agrees
#'   with the decisions taken by the simulation engine. The dose does not
#'   change when the next dose in the direction of the decision does not
#'   exist or has been excluded.
#'
#' @references
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#' @examples
#' decisions <- pop_decision_table(target = 0.25, max_n = 18)
#' print(decisions, cohort_size = 3)
#'
#' # One DLT out of three patients: stay
#' decisions["1", "3"]
#'
#' @seealso \code{\link{pop_boundary}}, \code{\link{plot.pop_decision_table}},
#'   \code{\link{boin_decision_table}}
#'
#' @export
pop_decision_table <- function(target, max_n, cutoff_transition = 2.5,
                               cutoff_exclusion = 5 / 24) {

  bound <- pop_boundary(target, max_n, cutoff_transition = cutoff_transition,
                        cutoff_exclusion = cutoff_exclusion)
  max_n <- as.integer(max_n)

  out <- matrix(NA_character_, nrow = max_n + 1L, ncol = max_n,
                dimnames = list(0:max_n, seq_len(max_n)))
  for (k in seq_len(max_n)) {
    y <- 0:k
    decision <- rep("S", length(y))
    # A comparison with a missing boundary selects nothing.
    decision[which(y <= bound$b_esc[k])] <- "E"
    decision[which(y >= bound$b_deesc[k])] <- "D"
    decision[which(y <= bound$b_low[k])] <- "EE"
    decision[which(y >= bound$b_elim[k])] <- "DE"
    out[seq_along(y), k] <- decision
  }

  class(out) <- c("pop_decision_table", "matrix", "array")
  out
}
