#' Simulate PoP Trials
#'
#' @description
#'   Run the posterior predictive (PoP) design of Fu, Zhou and Lee (2025) over
#'   many simulated trials and return the patient and DLT counts at every
#'   dose. This is the simulation engine behind \code{\link{sim_pop}}, exposed
#'   for users who want the raw trial data.
#'
#' @inheritParams pop_boundary
#'
#' @param p_true
#'   Numeric vector. True DLT probability at each dose level, in increasing
#'   dose order.
#'
#' @param n_cohort
#'   Integer scalar. Number of cohorts in a trial.
#'
#' @param cohort_size
#'   Integer scalar or vector. Number of patients per cohort. A scalar is
#'   used for every cohort. A vector shorter than \code{n_cohort} is padded
#'   with its last element and a longer one is truncated.
#'
#' @param n_trials
#'   Integer scalar. Number of trials to simulate. Defaults to 10000.
#'
#' @param start_dose
#'   Integer scalar. Dose level for the first patient. Defaults to 1.
#'
#' @param titration
#'   Logical scalar. Treat one patient per dose until the first DLT, as in
#'   the simulations of the article. Defaults to \code{FALSE}. See Details.
#'
#' @param n_earlystop
#'   Integer scalar or \code{NULL}. The trial stops once this many patients
#'   have been treated at the current dose. Defaults to \code{NULL}, no such
#'   stop, as in the article.
#'
#' @param n_earlystop_rule
#'   Character scalar, either \code{"with_stay"} or \code{"simple"}. Under
#'   \code{"with_stay"} the trial stops at \code{n_earlystop} only when the
#'   design would remain at the current dose. Under \code{"simple"} it stops
#'   as soon as the threshold is reached.
#'
#' @param seed
#'   Integer scalar or \code{NULL}. Random seed. When \code{NULL} the current
#'   state of the random number generator is used. The state of the calling
#'   session is restored on exit. Defaults to 123.
#'
#' @param paired
#'   Logical scalar. Give each simulated patient the same latent outcomes
#'   whatever the design, so that designs simulated with the same \code{seed}
#'   can be compared with few trials, see \code{\link{oc_difference}}.
#'   Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{c("pop_trials", "boin_trials")}, which is a list
#'   with components
#'   \item{n_pts}{Integer matrix, \code{n_trials} by number of doses, of
#'     patients treated.}
#'   \item{n_tox}{Integer matrix of the same shape, of DLTs observed.}
#'   \item{eliminated}{Logical matrix of the same shape, marking doses
#'     excluded as too toxic during the trial.}
#'   \item{subtherapeutic}{Logical matrix of the same shape, marking doses
#'     excluded as subtherapeutic during the trial.}
#'   \item{cohorts_used}{Integer vector of cohorts completed in each trial,
#'     without the patients of the titration.}
#'   \item{stop_reason}{Character vector giving why each trial ended.}
#'   \item{boundary}{The \code{pop_boundary} object used.}
#'   \item{design}{The name of the design, \code{"PoP"}.}
#'   \item{settings}{List of the design parameters.}
#'
#' @details
#'   After every cohort the decision is read from the boundaries of
#'   \code{\link{pop_boundary}}. Doses are excluded first; the trial ends
#'   when no dose is left. The dose then moves by one level, unless the next
#'   dose in that direction does not exist or has been excluded, in which case
#'   the next cohort is treated at the current dose. The last cohort is cut
#'   short when the maximum sample size, the sum of the cohort sizes, is
#'   reached.
#'
#'   With \code{titration = TRUE} one patient is treated at each dose from the
#'   starting dose upward until the first DLT or until the highest dose has
#'   been reached. The first DLT is followed by the decision for one patient,
#'   which is a de-escalation by one level with the default cutoffs, and
#'   without a DLT the trial goes on at the highest dose. Full cohorts follow,
#'   the patients of the titration count toward the maximum sample size, and
#'   no dose is excluded during the titration. The article does not describe
#'   these details; they follow the program of its authors. This titration
#'   differs from that of \code{\link{boin_simulate}}, which fills up the
#'   cohort at the dose of the first DLT.
#'
#'   One uniform variate is drawn per patient, in enrollment order. Possible
#'   values of \code{stop_reason} are \code{"all_doses_excluded"},
#'   \code{"n_earlystop"} and \code{"max_sample_size"}.
#'
#' @references
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#' @examples
#' trials <- pop_simulate(
#'   target = 0.25,
#'   p_true = c(0.05, 0.10, 0.25, 0.32, 0.50, 0.60),
#'   n_cohort = 12,
#'   cohort_size = 3,
#'   n_trials = 200,
#'   seed = 123
#' )
#' trials
#'
#' head(trials$n_pts)
#' table(trials$stop_reason)
#'
#' @seealso \code{\link{sim_pop}}, \code{\link{pop_boundary}},
#'   \code{\link{boin_select_mtd}}
#'
#' @export
pop_simulate <- function(target, p_true, n_cohort, cohort_size,
                         n_trials = 10000, start_dose = 1,
                         cutoff_transition = 2.5, cutoff_exclusion = 5 / 24,
                         titration = FALSE, n_earlystop = NULL,
                         n_earlystop_rule = c("with_stay", "simple"),
                         seed = 123, paired = FALSE) {

  n_earlystop_rule <- match.arg(n_earlystop_rule)

  check_p_true(p_true)
  check_count(n_cohort, "n_cohort", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(start_dose, "start_dose", 1L)
  check_flag(titration, "titration")
  if (!is.null(n_earlystop)) check_count(n_earlystop, "n_earlystop", 1L)

  n_doses <- length(p_true)
  if (start_dose > n_doses) {
    stop("'start_dose' must not exceed the number of doses in 'p_true'",
         call. = FALSE)
  }

  cohort_size_vec <- expand_cohort_size(cohort_size, n_cohort)
  max_total_pts <- sum(cohort_size_vec)

  bound <- pop_boundary(target, max_total_pts,
                        cutoff_transition = cutoff_transition,
                        cutoff_exclusion = cutoff_exclusion)

  # The engine encodes a missing boundary by a number no count of DLTs
  # reaches.
  fill <- function(b, value) as.integer(ifelse(is.na(b), value, b))

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  res <- pop_simulate_cpp(
    n_trials = as.integer(n_trials),
    p_true = scenario_rows(p_true),
    cohort_size = cohort_size_vec,
    start_dose = as.integer(start_dose),
    titration = titration,
    n_earlystop = if (is.null(n_earlystop)) 0L else as.integer(n_earlystop),
    early_stop_simple = identical(n_earlystop_rule, "simple"),
    b_esc = fill(bound$b_esc, -1L),
    b_deesc = fill(bound$b_deesc, bound$n + 1L),
    b_low = fill(bound$b_low, -1L),
    b_elim = fill(bound$b_elim, bound$n + 1L),
    max_total_pts = as.integer(max_total_pts),
    paired_key = paired_key(paired)
  )

  reasons <- c("all_doses_excluded", "n_earlystop", "max_sample_size")

  dose_names <- paste0("DL", seq_len(n_doses))
  colnames(res$n_pts) <- dose_names
  colnames(res$n_tox) <- dose_names
  colnames(res$eliminated) <- dose_names
  colnames(res$subtherapeutic) <- dose_names

  structure(
    list(
      n_pts = res$n_pts,
      n_tox = res$n_tox,
      eliminated = res$eliminated,
      subtherapeutic = res$subtherapeutic,
      cohorts_used = res$cohorts_used,
      stop_reason = reasons[res$stop_code + 1L],
      boundary = bound,
      design = "PoP",
      settings = list(
        target = target,
        p_true = p_true,
        n_cohort = n_cohort,
        cohort_size = cohort_size_vec,
        n_trials = n_trials,
        start_dose = start_dose,
        cutoff_transition = cutoff_transition,
        cutoff_exclusion = cutoff_exclusion,
        titration = titration,
        n_earlystop = n_earlystop,
        n_earlystop_rule = n_earlystop_rule,
        max_total_pts = max_total_pts,
        seed = seed,
        paired = paired
      )
    ),
    class = c("pop_trials", "boin_trials")
  )
}
