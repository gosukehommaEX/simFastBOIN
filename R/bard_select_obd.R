#' Select the Optimal Biological Dose at the End of a BARD Trial
#'
#' @description
#'   Choose the optimal biological dose (OBD) between the two doses of the
#'   second stage of the BARD design of Zhao et al. (2025), from the numbers of
#'   patients with each outcome at each dose, by both rules of the article: the
#'   difference between the response rates and the utility.
#'
#' @param n_outcome
#'   Integer matrix with one row per dose, the lower dose first, and four
#'   columns, the numbers of patients with the outcomes (no response, DLT),
#'   (no response, no DLT), (response, DLT) and (response, no DLT) in one
#'   trial, or an integer array with dimensions trial by dose by outcome for
#'   several trials. A single row is a second stage with one dose.
#'
#' @param margin
#'   Numeric scalar. Non-inferiority margin \eqn{\delta} of the response rate.
#'   The lower dose is selected when its response rate is at most this much
#'   below that of the higher dose. Defaults to 0.05.
#'
#' @param utility
#'   Numeric vector of length four. Utility of the four outcomes, in the order
#'   of the columns of \code{n_outcome}. Defaults to \code{c(0, 30, 50, 100)},
#'   the values of the article.
#'
#' @param tox_upper
#'   Numeric scalar. Highest acceptable DLT probability, \eqn{\phi_T} of the
#'   article. Defaults to 0.30.
#'
#' @param resp_lower
#'   Numeric scalar. Lowest acceptable response probability, \eqn{\phi_E} of
#'   the article. Defaults to 0.20.
#'
#' @param cutoff_tox
#'   Numeric scalar. A dose is not admissible when the posterior probability of
#'   a DLT probability above \code{tox_upper} is above this value.
#'   Defaults to 0.90.
#'
#' @param cutoff_resp
#'   Numeric scalar. A dose is not admissible when the posterior probability of
#'   a response probability below \code{resp_lower} is above this value.
#'   Defaults to 0.95.
#'
#' @param prior_tox
#'   Numeric vector of length two. Beta prior of the DLT probability.
#'   Defaults to \code{c(1, 1)}.
#'
#' @param prior_resp
#'   Numeric vector of length two. Beta prior of the response probability.
#'   Defaults to \code{c(1, 1)}.
#'
#' @return
#'   A data frame with one row per trial and columns
#'   \item{trial}{Trial index.}
#'   \item{obd_margin}{Row of the dose selected by the difference between the
#'     response rates: 1 for the lower dose and 2 for the higher one, or
#'     \code{NA} when no dose is admissible.}
#'   \item{obd_utility}{Row of the dose selected by the utility.}
#'   \item{admissible_1, admissible_2}{Whether each dose is admissible.}
#'   \item{prob_toxic_1, prob_toxic_2}{Posterior probability of a DLT
#'     probability above \code{tox_upper}, after the adjustment described in
#'     the details.}
#'   \item{prob_futile_1, prob_futile_2}{Posterior probability of a response
#'     probability below \code{resp_lower}.}
#'   \item{utility_1, utility_2}{Posterior mean utility.}
#'
#' @details
#'   A dose is admissible when it meets both the safety and the efficacy
#'   criterion. When only one dose does, it is the OBD under both rules. When
#'   the lower dose has a higher posterior probability of excessive toxicity
#'   than the higher dose, the two probabilities are made monotone by isotonic
#'   regression first, that is, both are replaced by their mean weighted by the
#'   numbers of patients. The article states neither the weights nor the priors
#'   \code{prior_tox} and \code{prior_resp}.
#'
#'   When both doses are admissible, the first rule selects the lower dose if
#'   the response rate of the higher dose exceeds that of the lower dose by no
#'   more than \code{margin}, and the higher dose otherwise. The formula in the
#'   article has the difference the other way round, which contradicts the
#'   explanation next to it, that the lower dose is selected when its efficacy
#'   is non-inferior, and the published results. The second rule selects the
#'   dose with the larger posterior mean utility, the lower one among ties. The
#'   prior of the four outcome probabilities is a Dirichlet distribution with
#'   parameters 0.25, as in \code{\link{uboin_select_obd}}; the article leaves
#'   the parameters open.
#'
#' @references
#'   Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless Two-Stage
#'   Dose Optimization Design Integrating Backfill and Adaptive Randomization.
#'   Clinical Trials, 22(4), 393-404. \doi{10.1177/17407745251350596}
#'
#' @examples
#' # 20 patients per dose: 6 responses at the lower dose, 8 at the higher one
#' n_outcome <- rbind(
#'   low  = c(1, 13, 1, 5),
#'   high = c(3, 9, 2, 6)
#' )
#' bard_select_obd(n_outcome)
#'
#' @seealso \code{\link{sim_bard}}, \code{\link{bard_randomize}}
#' @export
bard_select_obd <- function(n_outcome, margin = 0.05,
                            utility = c(0, 30, 50, 100), tox_upper = 0.30,
                            resp_lower = 0.20, cutoff_tox = 0.90,
                            cutoff_resp = 0.95, prior_tox = c(1, 1),
                            prior_resp = c(1, 1)) {

  if (!is.numeric(n_outcome) || any(is.na(n_outcome)) ||
      any(n_outcome < 0) || any(n_outcome != round(n_outcome))) {
    stop("'n_outcome' must hold non-negative whole numbers", call. = FALSE)
  }
  dims <- dim(n_outcome)
  if (length(dims) == 2L) {
    dims <- c(1L, dims)
    n_outcome <- array(n_outcome, dims)
  } else if (length(dims) != 3L) {
    stop("'n_outcome' must be a matrix for one trial, or an array with ",
         "dimensions trial by dose by outcome", call. = FALSE)
  }
  if (!dims[2L] %in% 1:2 || dims[3L] != 4L) {
    stop("'n_outcome' must have one or two doses and four outcomes",
         call. = FALSE)
  }
  storage.mode(n_outcome) <- "integer"
  max_n <- max(1L, max(apply(n_outcome, c(1L, 2L), sum)))
  rules <- bard_check_rules(margin, utility, tox_upper, resp_lower, cutoff_tox,
                            cutoff_resp, prior_tox, prior_resp, max_n = max_n)

  res <- bard_select_cpp(n_outcome, dims[1L], dims[2L], rules)

  out <- data.frame(trial = seq_len(dims[1L]), obd_margin = res$obd_margin,
                    obd_utility = res$obd_utility)
  for (part in c("admissible", "prob_toxic", "prob_futile", "utility")) {
    columns <- res[[part]]
    colnames(columns) <- paste0(part, "_", seq_len(dims[2L]))
    out <- cbind(out, as.data.frame(columns))
  }
  out
}
