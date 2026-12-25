#' Operating Characteristics of the PoP Design
#'
#' @description
#'   Simulate trials of the posterior predictive (PoP) design of Fu, Zhou and
#'   Lee (2025), which compares the current dose with the target by a
#'   predictive Bayes factor, and summarize how often each dose is selected as
#'   the MTD and how the patients are distributed over the doses.
#'
#' @inheritParams pop_simulate
#'
#' @param cutoff_eli
#'   Numeric scalar. A dose with \code{n_elimination} patients or more is not
#'   eligible as the MTD, with all higher doses, when the posterior
#'   probability that its DLT probability exceeds the target is above this
#'   value. Defaults to 0.95.
#'
#' @param n_elimination
#'   Integer scalar. Number of patients a dose needs for this rule. Defaults
#'   to 3, as in the text of the article. See Details for cohorts of one or
#'   two patients.
#'
#' @param min_mtd_sample
#'   Integer scalar. Smallest number of patients a dose must have been given
#'   to be selected as the MTD. Defaults to 1.
#'
#' @param overdose_cutoff
#'   Numeric scalar or \code{NULL}. Doses with a true DLT probability above
#'   this value count as overdoses in the summary. Defaults to \code{NULL},
#'   the target.
#'
#' @param keep_trials
#'   Logical scalar. Keep the trial level data in the result. Defaults to
#'   \code{FALSE}.
#'
#' @param verbose
#'   Logical scalar. Report the progress in messages. Defaults to
#'   \code{FALSE}.
#'
#' @return
#'   An object of class \code{c("pop_oc", "boin_oc")}, a list with the
#'   components of the result of \code{\link{sim_boin}}, except for
#'   \code{lambda_e} and \code{lambda_d}, and in addition
#'   \item{design}{The name of the design, \code{"PoP"}.}
#'   \item{cutoff_transition, cutoff_exclusion}{The cutoffs of the predictive
#'     Bayes factor.}
#'   \item{boundary}{The \code{pop_boundary} object used.}
#'
#' @details
#'   The trials are simulated by \code{\link{pop_simulate}}. The MTD is
#'   selected as in the BOIN design, by isotonic regression and with the
#'   elimination rule of \code{cutoff_eli}, see
#'   \code{\link{boin_select_mtd}}. The exclusion of doses during the trial
#'   concerns the treatment of patients only: a trial that ends because the
#'   highest dose is excluded as subtherapeutic can select that dose as the
#'   MTD.
#'
#'   With cohorts of one or two patients a trial can end because the lowest
#'   dose is excluded as too toxic after two patients. With the default of
#'   \code{n_elimination} this dose can still be selected. The simulations of
#'   the article apply the elimination rule to any number of patients, that is
#'   \code{n_elimination = 1}, and select no dose in this case. Cohorts of three
#'   patients or more give the same results either way.
#'
#'   The operating characteristics of the article are those with
#'   \code{titration = TRUE}, \code{n_elimination = 1} and cohorts of one
#'   patient (see \code{inst/reproduce/reproduce_Fu2025.R}).
#'
#'   The result can be passed to \code{\link{oc_results}} and
#'   \code{\link{oc_compare}}, where it appears under the name PoP.
#'
#' @references
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#' @examples
#' # Scenario 2 of Table 3 of Fu, Zhou and Lee (2025)
#' oc <- sim_pop(
#'   target = 0.25,
#'   p_true = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
#'   n_cohort = 36,
#'   cohort_size = 1,
#'   titration = TRUE,
#'   n_elimination = 1,
#'   n_trials = 500,
#'   seed = 123
#' )
#' oc
#'
#' @seealso \code{\link{pop_boundary}}, \code{\link{pop_decision_table}},
#'   \code{\link{pop_simulate}}, \code{\link{sim_pop_multi}},
#'   \code{\link{sim_boin}}
#'
#' @export
sim_pop <- function(target, p_true, n_cohort, cohort_size, n_trials = 10000,
                    start_dose = 1, cutoff_transition = 2.5,
                    cutoff_exclusion = 5 / 24, titration = FALSE,
                    n_earlystop = NULL,
                    n_earlystop_rule = c("with_stay", "simple"),
                    cutoff_eli = 0.95, n_elimination = 3, min_mtd_sample = 1,
                    overdose_cutoff = NULL, keep_trials = FALSE,
                    verbose = FALSE, seed = 123, paired = FALSE) {

  call_expr <- match.call()
  n_earlystop_rule <- match.arg(n_earlystop_rule)

  if (verbose) message("Simulating ", n_trials, " trials ...")

  trials <- pop_simulate(
    target = target, p_true = p_true, n_cohort = n_cohort,
    cohort_size = cohort_size, n_trials = n_trials, start_dose = start_dose,
    cutoff_transition = cutoff_transition,
    cutoff_exclusion = cutoff_exclusion, titration = titration,
    n_earlystop = n_earlystop, n_earlystop_rule = n_earlystop_rule,
    seed = seed, paired = paired
  )

  if (verbose) message("Selecting the MTD ...")

  selection <- boin_select_mtd(
    n_pts = trials$n_pts, n_tox = trials$n_tox, target = target,
    cutoff_eli = cutoff_eli, min_mtd_sample = min_mtd_sample,
    n_elimination = n_elimination
  )

  trials$settings$cutoff_eli <- cutoff_eli
  trials$settings$n_elimination <- n_elimination
  out <- mtd_oc_summary(trials, selection, p_true, target,
                        overdose_cutoff = overdose_cutoff,
                        keep_trials = keep_trials)
  if (keep_trials) out$trials$subtherapeutic <- trials$subtherapeutic

  if (verbose) message("Done.")

  out$design <- "PoP"
  out$cutoff_transition <- cutoff_transition
  out$cutoff_exclusion <- cutoff_exclusion
  out$boundary <- trials$boundary
  out$call <- call_expr

  structure(out, class = c("pop_oc", "boin_oc"))
}
