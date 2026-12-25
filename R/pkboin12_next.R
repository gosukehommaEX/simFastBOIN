#' Next Dose in a PKBOIN-12 Trial
#'
#' @description
#'   Decide the dose of the next cohort of a trial run with the PKBOIN-12
#'   design of Sun and Tu (2025) from the DLTs, the responses and the PK values
#'   of the patients so far. The rules are those of \code{\link{sim_pkboin12}},
#'   so the decisions taken during the trial are the ones whose operating
#'   characteristics it reports.
#'
#' @inheritParams sim_pkboin12
#' @inheritParams tite_pkboin12_next
#'
#' @param patients
#'   Data frame with one row per patient and the columns
#'   \describe{
#'     \item{\code{dose}}{Dose level of the patient, from 1.}
#'     \item{\code{cohort}}{Number of the cohort, 1, 2, ..., in the order of
#'       entry.}
#'     \item{\code{dlt}}{1 for a DLT and 0 otherwise.}
#'     \item{\code{resp}}{1 for a response and 0 otherwise.}
#'     \item{\code{pk}}{PK value of the patient, for example the AUC.}
#'   }
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. \code{doses} holds
#'   the DLT and response rates, the mean PK value, the probability that the
#'   true mean is below \code{pk_target} (\code{prob_low}) and the desirability
#'   of every dose, the posterior probability that its mean utility exceeds the
#'   benchmark.
#'
#' @details
#'   The current dose is the dose of the last cohort, also when it is not the
#'   one that the design had called for. Doses excluded for their low exposure
#'   stay excluded, so the function takes the decisions after the earlier
#'   cohorts again. With \code{tie_break = "random"} the function returns all
#'   tied doses in \code{next_dose}. The maximum number of cohorts is not
#'   checked.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(1), e2444.
#'   \doi{10.1002/pst.2444}
#'
#' @examples
#' patients <- data.frame(
#'   dose   = c(1, 1, 1, 2, 2, 2),
#'   cohort = c(1, 1, 1, 2, 2, 2),
#'   dlt    = c(0, 0, 0, 0, 1, 0),
#'   resp   = c(0, 1, 0, 1, 1, 0),
#'   pk     = c(1500, 2100, 1800, 3900, 4600, 3500)
#' )
#' x <- pkboin12_next(target = 0.35, target_resp = 0.25, patients = patients,
#'                    n_doses = 5, pk_target = 6000)
#' x
#' x$next_dose
#'
#' @seealso \code{\link{sim_pkboin12}}, \code{\link{plot.dose_next}}
#' @export
pkboin12_next <- function(target, target_resp, patients, n_doses, pk_target,
                          n_earlystop = NULL,
                          n_earlystop_rule = c("with_stay", "simple"),
                          p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                          cutoff_eli_resp = 0.90, psi00 = 40, psi11 = 60,
                          benchmark_weight = 0.5, utility_prior = c(1, 1),
                          n_star = 6, n_explore = 9,
                          tie_break = c("higher", "random"), pk_low = NULL,
                          cutoff_eli_pk = 0.95, n_eli_pk = 6) {

  check_count(n_doses, "n_doses", 1L)
  pts <- next_dose_cohorts(patients, n_doses, c("dlt", "resp", "pk"))
  if (!all(pts$dlt %in% c(0, 1)) || !all(pts$resp %in% c(0, 1))) {
    stop("the columns 'dlt' and 'resp' of 'patients' must hold 0 or 1",
         call. = FALSE)
  }
  # Every outcome of a cohort is known when the next one enters: the number of
  # the cohort serves as the time.
  pts$enter <- as.numeric(pts$cohort)
  pts$end_tox <- pts$enter
  pts$end_resp <- pts$enter
  boin12_next_dose(
    design = "PKBOIN-12", target = target, target_resp = target_resp,
    patients = pts, time = max(pts$cohort), dims = n_doses,
    current = pts$dose[length(pts$dose)] + 1L, window = 1, resp_window = 1,
    rules = list(
      min_completed_share = 0, pending_estimate = "conditional",
      n_earlystop = n_earlystop, n_earlystop_rule = match.arg(n_earlystop_rule),
      p_saf = p_saf, p_tox = p_tox, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, psi00 = psi00, psi11 = psi11,
      benchmark_weight = benchmark_weight, utility_prior = utility_prior,
      n_star = n_star, n_explore = n_explore,
      tie_break = match.arg(tie_break), no_candidate = "nearest",
      explore_from = "any"
    ),
    pk = list(pk_target = pk_target, pk_low = pk_low,
              cutoff_eli_pk = cutoff_eli_pk, n_eli_pk = n_eli_pk),
    settings = list(n_doses = n_doses)
  )
}
