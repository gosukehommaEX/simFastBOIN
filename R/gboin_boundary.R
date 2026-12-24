#' Decision Boundaries of the gBOIN Design
#'
#' @description
#'   Tabulate the boundaries of the gBOIN design of Mu et al. (2019) for
#'   toxicity grades that carry scores: the total toxicity scores of the
#'   patients at a dose that lead to escalation, de-escalation and
#'   elimination, for every number of patients. They are the rules of
#'   \code{\link{gboin_simulate}}, written for the totals that the scores of
#'   the trial can give.
#'
#' @param target
#'   Numeric scalar. Target value of the mean normalized toxicity score, as in
#'   \code{\link{gboin_simulate}}: the target of the mean score divided by the
#'   largest score.
#'
#' @param score
#'   Numeric vector. Score of each toxicity category, for example
#'   \code{c(0, 0.5, 1, 1.5)} for grades 0 or 1, 2, 3 and 4.
#'
#' @param max_n
#'   Integer scalar. Largest number of patients that can be treated at a
#'   single dose.
#'
#' @param p_saf
#'   Numeric scalar. Highest mean normalized score deemed subtherapeutic.
#'   Defaults to \code{0.6 * target}.
#'
#' @param p_tox
#'   Numeric scalar. Lowest mean normalized score deemed overly toxic.
#'   Defaults to \code{1.4 * target}.
#'
#' @param cutoff_eli
#'   Numeric scalar. Posterior probability cutoff for dose elimination.
#'   Defaults to 0.95.
#'
#' @param extrasafe
#'   Logical scalar. When \code{TRUE}, also tabulate the safety stopping
#'   boundary applied at the lowest dose. Defaults to \code{FALSE}.
#'
#' @param offset
#'   Numeric scalar between 0 and 0.5. Amount by which \code{cutoff_eli} is
#'   relaxed for the safety stopping rule. Defaults to 0.05.
#'
#' @param elim_rule
#'   Character scalar, either \code{"posterior"} (the default) or
#'   \code{"count"}. How a dose is eliminated, see
#'   \code{\link{gboin_simulate}}.
#'
#' @return
#'   An object of class \code{gboin_boundary}, which is a list with components
#'   \item{n}{Number of patients, 1 to \code{max_n}.}
#'   \item{b_esc}{Escalate when the total score is at most this value;
#'     \code{NA} when no total score escalates.}
#'   \item{b_deesc}{De-escalate when the total score is at least this value.}
#'   \item{b_elim}{Eliminate the dose when the total score is at least this
#'     value; \code{NA} when no total score eliminates it.}
#'   \item{b_stop}{Safety stopping boundary at the lowest dose, all \code{NA}
#'     unless \code{extrasafe} is \code{TRUE}.}
#'   \item{limits}{Matrix with one row per number of patients and the columns
#'     \code{"esc"}, \code{"deesc"} and \code{"elim"}: the limits themselves,
#'     on the scale of the total score, before they are moved to a total that
#'     the scores can give.}
#'   \item{lambda_e, lambda_d}{The boundaries of the mean normalized score.}
#'   together with the design parameters used.
#'
#' @details
#'   With \code{x} the total of the scores of the \code{n} patients at a dose
#'   divided by the largest score, the design escalates when
#'   \code{x / n <= lambda_e}, de-escalates when \code{x / n >= lambda_d} and
#'   eliminates the dose, from three patients on, when the posterior
#'   probability that its mean normalized score exceeds \code{target} is above
#'   \code{cutoff_eli}. An eliminated dose is always left for the dose below.
#'
#'   The boundaries are given for the total of the scores as they are, not
#'   normalized. Only some totals can occur, multiples of 0.5 for the scores
#'   \code{c(0, 0.5, 1, 1.5)}, and \code{b_esc} is the largest of them that
#'   escalates, \code{b_deesc}, \code{b_elim} and \code{b_stop} the smallest
#'   that de-escalate, eliminate the dose and stop the trial. With the scores
#'   \code{c(0, 1)} the total is the number of DLTs, and the boundaries are
#'   those of \code{\link{boin_boundary}} as long as the de-escalation
#'   boundary is below the elimination boundary.
#'
#' @references
#'   Mu, R., Yuan, Y., Xu, J., Mandrekar, S. J. and Yin, J. (2019). gBOIN: a
#'   unified model-assisted phase I trial design accounting for toxicity
#'   grades, and binary or continuous end points. Journal of the Royal
#'   Statistical Society: Series C, 68, 289-308. \doi{10.1111/rssc.12263}
#'
#' @examples
#' # Equivalent toxicity scores with a target of 0.47 and a largest score of 1.5
#' gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5), max_n = 12)
#'
#' # With the scores 0 and 1 the boundaries are those of the BOIN design
#' gboin_boundary(target = 0.30, score = c(0, 1), max_n = 9)$b_esc
#' boin_boundary(target = 0.30, max_n = 9)$b_esc
#'
#' @seealso \code{\link{print.gboin_boundary}},
#'   \code{\link{plot.gboin_boundary}}, \code{\link{gboin_simulate}},
#'   \code{\link{boin_boundary}}
#'
#' @export
gboin_boundary <- function(target, score, max_n, p_saf = NULL, p_tox = NULL,
                           cutoff_eli = 0.95, extrasafe = FALSE,
                           offset = 0.05,
                           elim_rule = c("posterior", "count")) {

  elim_rule <- match.arg(elim_rule)
  if (!is.numeric(score) || length(score) < 2L || any(!is.finite(score)) ||
      any(score < 0) || max(score) <= 0) {
    stop("'score' must hold at least two non-negative scores, not all zero",
         call. = FALSE)
  }
  base <- boin_boundary(target, max_n, p_saf = p_saf, p_tox = p_tox,
                        cutoff_eli = cutoff_eli, extrasafe = extrasafe,
                        offset = offset)
  largest <- max(score)
  n <- base$n

  # The total normalized score above which the posterior probability of a
  # mean score above the target exceeds a cutoff; NA when none does.
  posterior <- function(x, k) {
    stats::pbeta(target, x + 1, k - x + 1, lower.tail = FALSE)
  }
  posterior_limit <- function(k, cutoff) {
    if (k < 3L || posterior(k, k) <= cutoff) return(NA_real_)
    if (posterior(0, k) > cutoff) return(0)
    stats::uniroot(function(x) posterior(x, k) - cutoff, c(0, k),
                   tol = 1e-12)$root
  }
  if (elim_rule == "count") {
    lim_elim <- as.numeric(base$b_elim)
  } else {
    lim_elim <- vapply(n, posterior_limit, numeric(1), cutoff = cutoff_eli)
  }

  b_esc <- b_deesc <- b_elim <- b_stop <- rep(NA_real_, length(n))
  totals <- 0
  for (k in n) {
    # Every total score that k patients can have.
    totals <- sort(unique(round(as.vector(outer(totals, score, "+")), 10)))
    x <- totals / largest
    gone <- if (elim_rule == "count") {
      !is.na(base$b_elim[k]) & x >= base$b_elim[k]
    } else {
      k >= 3L & posterior(x, k) > cutoff_eli
    }
    first <- function(hit) if (any(hit)) min(totals[hit]) else NA_real_
    esc <- x <= base$lambda_e * k & !gone
    if (any(esc)) b_esc[k] <- max(totals[esc])
    b_deesc[k] <- first(x >= base$lambda_d * k | gone)
    b_elim[k] <- first(gone)
    # As in the simulation, the safety rule applies from the number of
    # patients on at which a dose can be eliminated.
    if (extrasafe && k >= 3L && !is.na(lim_elim[k])) {
      b_stop[k] <- first(posterior(x, k) > cutoff_eli - offset)
    }
  }

  structure(
    list(
      n = n,
      b_esc = b_esc,
      b_deesc = b_deesc,
      b_elim = b_elim,
      b_stop = b_stop,
      limits = largest * cbind(esc = base$lambda_e * n,
                               deesc = base$lambda_d * n, elim = lim_elim),
      lambda_e = base$lambda_e,
      lambda_d = base$lambda_d,
      score = as.numeric(score),
      target = target,
      p_saf = base$p_saf,
      p_tox = base$p_tox,
      cutoff_eli = cutoff_eli,
      extrasafe = extrasafe,
      offset = offset,
      elim_rule = elim_rule
    ),
    class = "gboin_boundary"
  )
}
