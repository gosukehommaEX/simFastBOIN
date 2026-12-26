#' Assign the Next Patient of the Second Stage of a BARD Trial
#'
#' @description
#'   Compute the probabilities with which the next patient of the second stage
#'   of the BARD design of Zhao et al. (2025) is assigned to each dose. The
#'   assignment is by minimization given the patients treated so far, those of
#'   the first stage included, so that the prognostic factors become balanced
#'   between the doses.
#'
#' @param counts
#'   A list with one matrix per prognostic factor. Each matrix has one row per
#'   dose and one column per level of the factor, and holds the numbers of
#'   patients treated so far, in both stages. Its column names, if any, name
#'   the levels.
#'
#' @param patient
#'   The levels of the new patient, one per factor in the order of
#'   \code{counts}: a character vector of column names or an integer vector of
#'   column numbers.
#'
#' @param prob_min
#'   Numeric scalar. Probability \eqn{r} that the patient is assigned to the
#'   dose that leaves the smallest imbalance. Between \eqn{1 / D} and 1, where
#'   \eqn{D} is the number of doses. The article recommends 0.85 to 0.95.
#'   Defaults to 0.95.
#'
#' @return
#'   A data frame with one row per dose and columns
#'   \item{dose}{Row name of the dose in \code{counts}, or its number.}
#'   \item{n}{Number of patients treated at the dose so far.}
#'   \item{imbalance}{Imbalance index \eqn{\omega} if the new patient is
#'     assigned to the dose.}
#'   \item{probability}{Probability of assigning the patient to the dose.}
#'
#' @details
#'   Only the patients who share a level with the new patient matter. For every
#'   factor, take the numbers of patients with the level of the new patient at
#'   each dose, once the new patient has been added to one of the doses. The
#'   imbalance index is the sum over the factors of the difference between
#'   these numbers, equation (1) of the article. With more than two doses the
#'   difference is the range, the largest number minus the smallest, as
#'   proposed by Pocock and Simon (1975).
#'
#'   The dose with the smallest index has the probability \code{prob_min}, and
#'   the other doses share the rest equally. Doses that are tied for the
#'   smallest index share \code{prob_min}. When every dose is tied, each has
#'   the same probability. The article does not discuss ties.
#'
#'   The function returns probabilities and draws no random number. To assign
#'   the patient, draw from them, for example with
#'   \code{sample(res$dose, 1, prob = res$probability)}.
#'
#' @references
#'   Zhao, Y., Liu, R., Lin, J. and Yuan, Y. (2025). BARD: A Seamless Two-Stage
#'   Dose Optimization Design Integrating Backfill and Adaptive Randomization.
#'   Clinical Trials, 22(4), 393-404. \doi{10.1177/17407745251350596}
#'
#'   Pocock, S. J. and Simon, R. (1975). Sequential Treatment Assignment with
#'   Balancing for Prognostic Factors in the Controlled Clinical Trial.
#'   Biometrics, 31(1), 103-115.
#'
#' @examples
#' # Two factors: 10 patients at the lower dose and 12 at the higher one
#' counts <- list(
#'   ecog = matrix(c(4, 8, 6, 4), nrow = 2,
#'                 dimnames = list(c("DL2", "DL3"), c("0", "1"))),
#'   liver = matrix(c(7, 6, 3, 6), nrow = 2,
#'                  dimnames = list(c("DL2", "DL3"), c("no", "yes")))
#' )
#' bard_randomize(counts, patient = c("0", "yes"))
#'
#' @seealso \code{\link{sim_bard}}, \code{\link{bard_select_obd}}
#' @export
bard_randomize <- function(counts, patient, prob_min = 0.95) {

  if (is.matrix(counts)) counts <- list(counts)
  valid <- is.list(counts) && length(counts) > 0L &&
    all(vapply(counts, function(m) {
      is.matrix(m) && is.numeric(m) && nrow(m) >= 2L && ncol(m) >= 1L &&
        all(is.finite(m)) && all(m >= 0) && all(m == round(m))
    }, logical(1)))
  if (!valid) {
    stop("'counts' must be a list of matrices of non-negative whole numbers, ",
         "one per factor, with one row per dose", call. = FALSE)
  }
  n_doses <- nrow(counts[[1L]])
  n <- rowSums(counts[[1L]])
  same <- vapply(counts, function(m) {
    nrow(m) == n_doses && all(rowSums(m) == n)
  }, logical(1))
  if (!all(same)) {
    stop("the matrices of 'counts' must have the same doses and the same ",
         "number of patients at each dose", call. = FALSE)
  }

  if (length(patient) != length(counts) || anyNA(patient)) {
    stop("'patient' must hold one level per matrix of 'counts'", call. = FALSE)
  }
  column <- vapply(seq_along(counts), function(k) {
    m <- counts[[k]]
    value <- patient[[k]]
    if (is.character(value)) {
      match(value, colnames(m))
    } else if (is.numeric(value) && value %in% seq_len(ncol(m))) {
      as.integer(value)
    } else {
      NA_integer_
    }
  }, integer(1))
  if (anyNA(column)) {
    stop("'patient' must hold column names or column numbers of the matrices ",
         "of 'counts'", call. = FALSE)
  }

  if (!is.numeric(prob_min) || length(prob_min) != 1L ||
      !is.finite(prob_min) || prob_min < 1 / n_doses || prob_min > 1) {
    stop("'prob_min' must be a single number between 1 divided by the number ",
         "of doses and 1", call. = FALSE)
  }

  imbalance <- vapply(seq_len(n_doses), function(d) {
    sum(vapply(seq_along(counts), function(k) {
      level <- counts[[k]][, column[k]]
      level[d] <- level[d] + 1
      max(level) - min(level)
    }, numeric(1)))
  }, numeric(1))

  smallest <- imbalance == min(imbalance)
  probability <- if (all(smallest)) {
    rep(1 / n_doses, n_doses)
  } else {
    ifelse(smallest, prob_min / sum(smallest), (1 - prob_min) / sum(!smallest))
  }

  dose <- rownames(counts[[1L]])
  if (is.null(dose)) dose <- seq_len(n_doses)
  data.frame(dose = dose, n = as.numeric(n), imbalance = imbalance,
             probability = probability, stringsAsFactors = FALSE)
}
