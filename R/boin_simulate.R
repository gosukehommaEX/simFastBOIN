#' Simulate BOIN Trials
#'
#' @description
#'   Run the BOIN dose-finding algorithm over many simulated trials and return the
#'   patient and DLT counts at every dose. This is the simulation engine behind
#'   \code{\link{sim_boin}}, exposed for users who want the raw trial data.
#'
#' @param target
#'   Numeric scalar. Target DLT probability, for example 0.30.
#'
#' @param p_true
#'   Numeric vector. True DLT probability at each dose level, in increasing dose
#'   order.
#'
#' @param n_cohort
#'   Integer scalar. Number of cohorts in a trial.
#'
#' @param cohort_size
#'   Integer scalar or vector. Number of patients per cohort. A scalar is used for
#'   every cohort. A vector shorter than \code{n_cohort} is padded with its last
#'   element and a longer one is truncated.
#'
#' @param n_trials
#'   Integer scalar. Number of trials to simulate. Defaults to 10000.
#'
#' @param start_dose
#'   Integer scalar. Dose level for the first cohort. Defaults to 1. It is
#'   ignored when \code{titration} is \code{TRUE}, because the titration phase
#'   always begins at the lowest dose.
#'
#' @param n_earlystop
#'   Integer scalar. The trial stops once this many patients have been treated at
#'   the current dose and the design would stay there. Defaults to 18.
#'
#' @param p_saf
#'   Numeric scalar. Highest DLT probability deemed subtherapeutic.
#'   Defaults to \code{0.6 * target}.
#'
#' @param p_tox
#'   Numeric scalar. Lowest DLT probability deemed overly toxic.
#'   Defaults to \code{1.4 * target}.
#'
#' @param cutoff_eli
#'   Numeric scalar. Posterior probability cutoff for dose elimination.
#'   Defaults to 0.95.
#'
#' @param extrasafe
#'   Logical scalar. Apply the stricter safety stopping rule at the lowest dose.
#'   Defaults to \code{FALSE}.
#'
#' @param offset
#'   Numeric scalar between 0 and 0.5. Amount by which \code{cutoff_eli} is
#'   relaxed for the safety stopping rule. Defaults to 0.05.
#'
#' @param titration
#'   Logical scalar. Start with single patient cohorts until the first DLT is
#'   seen. Ignored when the first cohort size is one. Defaults to \code{FALSE}.
#'
#' @param titration_doses
#'   Integer scalar or \code{NULL}. Highest dose level that the titration
#'   treats with single patients. When no DLT is seen up to this dose, the next
#'   cohort, of full size, is treated at the dose above it, as in the
#'   accelerated BOIN design of Kojima et al. (2024). Needs
#'   \code{titration = TRUE}. Defaults to \code{NULL}, every dose, the
#'   titration of the BOIN package. When it is set, a value of
#'   \code{n_earlystop} of 6 or less, which the accelerated design uses, gives
#'   no warning.
#'
#' @param stay_on_1_of_3
#'   Logical scalar. When \code{TRUE}, one DLT out of three patients leads to
#'   staying at the current dose rather than de-escalating. Defaults to
#'   \code{FALSE}. See \code{\link{boin_boundary}}.
#'
#' @param n_earlystop_rule
#'   Character scalar, either \code{"with_stay"} or \code{"simple"}. Under
#'   \code{"with_stay"} the trial stops at \code{n_earlystop} only when the design
#'   would remain at the current dose, which is the rule used by the reference
#'   implementation. Under \code{"simple"} it stops as soon as the threshold is
#'   reached.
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
#'   An object of class \code{boin_trials}, which is a list with components
#'   \item{n_pts}{Integer matrix, \code{n_trials} by number of doses, of patients treated.}
#'   \item{n_tox}{Integer matrix of the same shape, of DLTs observed.}
#'   \item{eliminated}{Logical matrix of the same shape, marking doses eliminated during the trial.}
#'   \item{cohorts_used}{Integer vector of cohorts completed in each trial.}
#'   \item{stop_reason}{Character vector giving why each trial ended.}
#'   \item{boundary}{The \code{boin_boundary} object used.}
#'   \item{settings}{List of the design parameters.}
#'
#' @details
#'   One uniform variate is drawn per patient, in enrollment order. Two details
#'   matter for reproducibility: the titration phase draws one variate per dose
#'   level whether or not it is used, and a cohort cut short by the maximum
#'   sample size still draws a full cohort's worth. This is the random number
#'   consumption of \code{BOIN::get.oc()}, so with the same seed and matching
#'   arguments a run reproduces the reference implementation trial by trial.
#'
#'   Possible values of \code{stop_reason} are \code{"lowest_dose_eliminated"},
#'   \code{"lowest_dose_too_toxic"}, \code{"n_earlystop"},
#'   \code{"max_sample_size"} and \code{"max_cohorts"}.
#'
#' @references
#'   Liu S. and Yuan, Y. (2015). Bayesian Optimal Interval Designs for Phase I Clinical
#'   Trials. Journal of the Royal Statistical Society: Series C, 64, 507-523.
#'
#'   Kojima, M., Wende, W. and Zhao, H. (2024). Tips for Accelerating BOIN
#'   Design. Therapeutic Innovation and Regulatory Science, 58, 1129-1137.
#'   \doi{10.1007/s43441-024-00692-9}
#'
#' @examples
#' trials <- boin_simulate(
#'   target = 0.30,
#'   p_true = c(0.05, 0.15, 0.30, 0.45, 0.60),
#'   n_cohort = 10,
#'   cohort_size = 3,
#'   n_trials = 200,
#'   seed = 123
#' )
#' trials
#'
#' head(trials$n_pts)
#' table(trials$stop_reason)
#'
#' @seealso \code{\link{sim_boin}}, \code{\link{boin_select_mtd}}
#'
#' @export
boin_simulate <- function(target, p_true, n_cohort, cohort_size,
                          n_trials = 10000, start_dose = 1, n_earlystop = 18,
                          p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                          extrasafe = FALSE, offset = 0.05, titration = FALSE,
                          stay_on_1_of_3 = FALSE,
                          n_earlystop_rule = c("with_stay", "simple"),
                          seed = 123, titration_doses = NULL, paired = FALSE) {

  n_earlystop_rule <- match.arg(n_earlystop_rule)

  check_p_true(p_true)
  check_count(n_cohort, "n_cohort", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(n_earlystop, "n_earlystop", 1L)
  check_count(start_dose, "start_dose", 1L)
  check_flag(titration, "titration")
  check_flag(stay_on_1_of_3, "stay_on_1_of_3")
  if (!is.null(titration_doses)) {
    check_count(titration_doses, "titration_doses", 1L)
    if (!titration) {
      stop("'titration_doses' needs 'titration = TRUE'", call. = FALSE)
    }
  }
  if (n_earlystop <= 6 && is.null(titration_doses)) {
    warning("'n_earlystop' is low; values between 9 and 18 are recommended",
            call. = FALSE)
  }

  n_doses <- length(p_true)
  if (start_dose > n_doses) {
    stop("'start_dose' must not exceed the number of doses in 'p_true'", call. = FALSE)
  }

  cohort_size_vec <- expand_cohort_size(cohort_size, n_cohort)

  # Titration needs a cohort size above one, otherwise it is the design itself.
  if (titration && cohort_size_vec[1L] == 1L) titration <- FALSE

  max_total_pts <- sum(cohort_size_vec)
  max_n <- max(max_total_pts, n_doses + max(cohort_size_vec))

  bound <- boin_boundary(target, max_n, p_saf = p_saf, p_tox = p_tox,
                         cutoff_eli = cutoff_eli, extrasafe = extrasafe,
                         offset = offset, stay_on_1_of_3 = stay_on_1_of_3)

  # The engine encodes a missing elimination boundary as zero.
  b_elim <- bound$b_elim
  b_elim[is.na(b_elim)] <- 0L

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  res <- boin_simulate_cpp(
    n_trials = as.integer(n_trials),
    p_true = scenario_rows(p_true),
    cohort_size = cohort_size_vec,
    start_dose = as.integer(start_dose),
    n_earlystop = as.integer(n_earlystop),
    early_stop_simple = identical(n_earlystop_rule, "simple"),
    titration = titration,
    titration_doses = if (is.null(titration_doses)) 0L else
      as.integer(min(titration_doses, n_doses)),
    extrasafe = extrasafe,
    target = as.numeric(target),
    cutoff_eli = as.numeric(cutoff_eli),
    offset = as.numeric(offset),
    b_esc = bound$b_esc,
    b_deesc = bound$b_deesc,
    b_elim = as.integer(b_elim),
    max_total_pts = as.integer(max_total_pts),
    paired_key = paired_key(paired)
  )

  reasons <- c("lowest_dose_eliminated", "lowest_dose_too_toxic",
               "n_earlystop", "max_sample_size", "max_cohorts")

  dose_names <- paste0("DL", seq_len(n_doses))
  colnames(res$n_pts) <- dose_names
  colnames(res$n_tox) <- dose_names
  colnames(res$eliminated) <- dose_names

  structure(
    list(
      n_pts = res$n_pts,
      n_tox = res$n_tox,
      eliminated = res$eliminated,
      cohorts_used = res$cohorts_used,
      stop_reason = reasons[res$stop_code + 1L],
      boundary = bound,
      settings = list(
        target = target,
        p_true = p_true,
        n_cohort = n_cohort,
        cohort_size = cohort_size_vec,
        n_trials = n_trials,
        start_dose = start_dose,
        n_earlystop = n_earlystop,
        n_earlystop_rule = n_earlystop_rule,
        p_saf = bound$p_saf,
        p_tox = bound$p_tox,
        cutoff_eli = cutoff_eli,
        extrasafe = extrasafe,
        offset = offset,
        titration = titration,
        titration_doses = titration_doses,
        stay_on_1_of_3 = stay_on_1_of_3,
        stay_on_1_of_3_applied = bound$stay_on_1_of_3_applied,
        max_total_pts = max_total_pts,
        seed = seed,
        paired = paired
      )
    ),
    class = "boin_trials"
  )
}
