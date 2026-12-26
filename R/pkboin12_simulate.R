#' Simulate PKBOIN-12 Trials
#'
#' @description
#'   Simulate trials of the PKBOIN-12 design of Sun and Tu (2025), which adds
#'   a pharmacokinetic (PK) outcome, such as the area under the concentration
#'   curve, to BOIN12 (Lin et al., 2020): the mean PK value observed at a dose
#'   opens or closes lower doses to the next cohort, and a dose with an
#'   inadequate exposure is excluded. Return the patients, DLTs, responses and
#'   mean PK values at every dose. This is the simulation engine behind
#'   \code{\link{sim_pkboin12}}.
#'
#' @inheritParams boin12_simulate
#'
#' @param pk_true
#'   Numeric vector. True mean PK value at each dose, positive and in
#'   non-decreasing order.
#'
#' @param pk_target
#'   Numeric scalar. Target of the mean PK value, the lowest mean at which the
#'   drug is expected to work.
#'
#' @param pk_low
#'   Numeric scalar or \code{NULL}. Inadequate mean PK value, below
#'   \code{pk_target}. Its midpoint with \code{pk_target} is the cutoff of the
#'   mean PK value observed at a dose. Defaults to \code{NULL}, which means
#'   \code{0.6 * pk_target} as in Sun and Tu (2025).
#'
#' @param cutoff_eli_pk
#'   Numeric scalar. Cutoff of the PK exclusion rule. Defaults to 0.95.
#'
#' @param n_eli_pk
#'   Integer scalar, at least 2. Number of patients at the current dose from
#'   which the PK exclusion rule applies. Defaults to 6.
#'
#' @param n_star
#'   Integer scalar. Number of patients at the current dose from which a DLT
#'   rate between the two boundaries no longer allows an escalation. Defaults
#'   to 6.
#'
#' @param n_explore
#'   Integer scalar. Number of patients at the current dose from which an
#'   untried next higher dose is explored when the DLT rate is below the
#'   de-escalation boundary. Defaults to 9.
#'
#' @param tie_break
#'   Character scalar. Choice between admissible doses with the same
#'   desirability: \code{"higher"} (the default) takes the highest of them,
#'   \code{"random"} takes one at random.
#'
#' @param pk_cv
#'   Numeric scalar. Coefficient of variation of the PK values of the patients
#'   at a dose, in the simulated data. Defaults to 0.25. With 0 every patient
#'   has the mean of the dose.
#'
#' @param pk_effect
#'   Numeric scalar. Effect of the PK value of a patient on the DLT and
#'   response probabilities, in the simulated data; see Details. Defaults to
#'   1; with 0 the probabilities are those of the dose.
#'
#' @param resp_cor
#'   Numeric scalar between -1 and 1. Correlation of the Gaussian copula that
#'   links the DLT and the response of a patient, given the PK value.
#'   Defaults to 0.
#'
#' @return
#'   An object of class \code{boin12_trials}, as returned by
#'   \code{\link{boin12_simulate}}, with \code{design} set to
#'   \code{"PKBOIN-12"} and two more matrices with one row per trial and one
#'   column per dose:
#'   \item{pk_mean}{Mean PK value observed at each dose, \code{NA} at the
#'     doses not tried.}
#'   \item{pk_excluded}{\code{TRUE} for the doses excluded by the PK exclusion
#'     rule.}
#'   The component \code{boundary} also has \code{pk_cut}, the cutoff of the
#'   mean PK value, and \code{stop_reason} can also be \code{"low_exposure"},
#'   the PK exclusion rule at the highest dose, which counts as an early stop.
#'
#' @details
#'   After each cohort, with \code{p_hat} the DLT rate at the current dose
#'   \code{d}, the design works as follows.
#'   \enumerate{
#'     \item Admissible doses: the exclusion rules of
#'       \code{\link{boin12_simulate}} for the DLTs and the responses are
#'       applied to every dose.
#'     \item PK exclusion: when at least \code{n_eli_pk} patients were treated
#'       at the current dose and the posterior probability that its mean PK
#'       value is below \code{pk_target} is above \code{cutoff_eli_pk}, the
#'       lowest dose below the current one that is still admissible is excluded
#'       for the rest of the trial. At the highest dose the trial stops
#'       instead, without an OBD.
#'     \item When no dose is admissible, the trial stops without an OBD.
#'     \item With at least \code{n_explore} patients at the current dose and
#'       \code{p_hat} below the de-escalation boundary, the next higher dose
#'       is explored when it has not been tried.
#'     \item Otherwise the next dose is the most desirable admissible dose
#'       from \code{d*} to \code{d + 1} when \code{p_hat} is at or below the
#'       escalation boundary, or below the de-escalation boundary with fewer
#'       than \code{n_star} patients; from \code{d*} to \code{d} when
#'       \code{p_hat} is between the boundaries with at least \code{n_star}
#'       patients; and from \code{d*} to \code{d - 1} when \code{p_hat} is at
#'       or above the de-escalation boundary. Here \code{d*} is
#'       \code{d - 1}, as in BOIN12, unless the mean PK value observed at
#'       \code{d} is above the cutoff \code{(pk_target + pk_low) / 2}. In that
#'       case \code{d*} is the lower of \code{d - 1} and the lowest dose tried
#'       whose observed mean is above the cutoff, so that a lower dose with an
#'       adequate exposure can be chosen without passing through the doses in
#'       between.
#'   }
#'   The desirability is that of BOIN12. When none of the doses compared is
#'   admissible, the next lower admissible dose is taken after a DLT rate at
#'   or above the de-escalation boundary, and the nearest admissible dose
#'   otherwise, ties to the lower dose, as in \code{\link{boin12_simulate}};
#'   Sun and Tu (2025) do not describe this case.
#'
#'   The posterior of the mean PK value of a dose is that of a normal mean
#'   restricted to positive values with a flat prior, the variance being
#'   replaced by the sample variance of the patients at the dose. It is the
#'   limit of the prior of Sun and Tu (2025) for a large prior variance.
#'
#'   In the simulated data, as in Section 3.1 of Sun and Tu (2025), the PK
#'   value \code{r} of a patient at a dose with the true mean \code{m} has a
#'   normal distribution with mean \code{m} and standard deviation
#'   \code{pk_cv * m}, restricted to positive values. The DLT probability of
#'   the patient is \code{p_true * (1 + pk_effect * (r - m) / m)}, limited to
#'   the range from 0 to 1, and the response probability follows from
#'   \code{p_resp} in the same way. Each patient draws three uniform variates,
#'   for the PK value, the DLT and the response, and with
#'   \code{tie_break = "random"} a decision among tied doses draws one more
#'   after those of the cohort.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(2), e2444.
#'   \doi{10.1002/pst.2444}
#'
#'   Lin, R., Zhou, Y., Yan, F., Li, D. and Yuan, Y. (2020). BOIN12: Bayesian
#'   optimal interval phase I/II trial design for utility-based dose finding
#'   in immunotherapy and targeted therapies. JCO Precision Oncology, 4,
#'   1393-1402. \doi{10.1200/PO.20.00257}
#'
#' @examples
#' # Scenario 5 of Sun and Tu (2025)
#' pkboin12_simulate(
#'   target = 0.35, target_resp = 0.25,
#'   p_true = c(0.03, 0.05, 0.10, 0.20, 0.30, 0.45),
#'   p_resp = c(0.10, 0.30, 0.45, 0.55, 0.55, 0.55),
#'   pk_true = c(1000, 2000, 4000, 6000, 7500, 9000), pk_target = 6000,
#'   n_cohort = 15, cohort_size = 3, n_trials = 200, seed = 123
#' )
#'
#' @seealso \code{\link{sim_pkboin12}}, \code{\link{pkboin12_select_obd}},
#'   \code{\link{tite_pkboin12_simulate}}, \code{\link{boin12_simulate}}
#'
#' @export
pkboin12_simulate <- function(target, target_resp, p_true, p_resp, pk_true,
                              pk_target, n_cohort, cohort_size,
                              n_trials = 10000, start_dose = 1,
                              n_earlystop = NULL,
                              n_earlystop_rule = c("with_stay", "simple"),
                              p_saf = NULL, p_tox = NULL, cutoff_eli = 0.95,
                              cutoff_eli_resp = 0.90, psi00 = 40, psi11 = 60,
                              benchmark_weight = 0.5,
                              utility_prior = c(1, 1), n_star = 6,
                              n_explore = 9,
                              tie_break = c("higher", "random"),
                              pk_low = NULL, cutoff_eli_pk = 0.95,
                              n_eli_pk = 6, pk_cv = 0.25, pk_effect = 1,
                              resp_cor = 0, seed = 123, paired = FALSE) {

  n_earlystop_rule <- match.arg(n_earlystop_rule)
  tie_break <- match.arg(tie_break)
  set <- pkboin12_settings(
    target = target, target_resp = target_resp, p_true = p_true,
    p_resp = p_resp, pk_true = pk_true, pk_target = pk_target,
    n_cohort = n_cohort, cohort_size = cohort_size, n_trials = n_trials,
    start_dose = start_dose, n_earlystop = n_earlystop,
    n_earlystop_rule = n_earlystop_rule, p_saf = p_saf, p_tox = p_tox,
    cutoff_eli = cutoff_eli, cutoff_eli_resp = cutoff_eli_resp,
    psi00 = psi00, psi11 = psi11, benchmark_weight = benchmark_weight,
    utility_prior = utility_prior, n_star = n_star, n_explore = n_explore,
    tie_break = tie_break, pk_low = pk_low, cutoff_eli_pk = cutoff_eli_pk,
    n_eli_pk = n_eli_pk, pk_cv = pk_cv, pk_effect = pk_effect,
    resp_cor = resp_cor, seed = seed, paired = paired
  )

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  res <- pkboin12_simulate_cpp(as.integer(n_trials), set$design, set$pk_part,
                               list(), paired_key = paired_key(paired))
  pkboin12_trials(res, "PKBOIN-12", set$boundary, set$settings)
}
