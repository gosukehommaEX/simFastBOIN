#' Difference Between Designs with Its Monte Carlo Error
#'
#' @description
#'   Estimate how much the operating characteristics of designs differ from
#'   those of a reference design, with the Monte Carlo standard error of the
#'   difference. When the designs were simulated with \code{paired = TRUE} and
#'   the same seed, their trials treat the same simulated patients, and the
#'   difference is estimated far more precisely than from independent trials,
#'   as shown by Sweeting et al. (2025). The result has \code{print()} and
#'   \code{plot()} methods.
#'
#' @param ...
#'   Design results, named by the design, as for \code{\link{oc_compare}}.
#'   They must have been simulated with \code{keep_trials = TRUE}. The result
#'   of \code{\link{oc_3p3}}, which is free of Monte Carlo error, is allowed
#'   as well. Results of \code{\link{sim_random_scenarios}} for the same
#'   scenarios can be compared with each other and need not keep their trials.
#'
#' @param truth
#'   The result of \code{\link{oc_scenarios}} for the same scenarios, as for
#'   \code{\link{oc_compare}}. Not used for results of
#'   \code{\link{sim_random_scenarios}}.
#'
#' @param reference
#'   The design with which the others are compared: its number among the
#'   designs, or its name. Defaults to 1, the first one.
#'
#' @param overdose_cutoff
#'   Numeric scalar or \code{NULL}. A dose whose true DLT probability is above
#'   this value is an overdose. Defaults to \code{NULL}, the \code{tox_limit}
#'   of \code{truth}. Not used for results of
#'   \code{\link{sim_random_scenarios}}, which have their own value.
#'
#' @param conf_level
#'   Numeric scalar. Level of the confidence intervals, which cover the Monte
#'   Carlo error only. Defaults to 0.95.
#'
#' @return
#'   A data frame of class \code{c("oc_difference", "data.frame")} with one
#'   row per scenario, design and quantity, and the columns
#'   \item{scenario, design, reference}{The scenario and the two designs.}
#'   \item{metric}{The quantity, one of the columns of the result of
#'     \code{\link{oc_compare}} from \code{pct_correct} to \code{duration}.}
#'   \item{value, value_reference}{The quantity for the design and for the
#'     reference.}
#'   \item{difference}{\code{value - value_reference}.}
#'   \item{se}{Monte Carlo standard error of the difference.}
#'   \item{lower, upper}{Limits of its confidence interval.}
#'   \item{paired}{Whether the trials of the two designs are paired.}
#'   \item{se_independent}{The standard error that independent trials, as many
#'     for each design, would have given.}
#'   \item{correlation}{Correlation of the quantity between the two designs
#'     over the trials, \code{NA} without pairing.}
#'   \item{efficiency}{Relative efficiency
#'     \code{(se_independent / se)^2}, the factor by which independent
#'     simulations would need more trials for the same precision; \code{NA}
#'     without pairing and when \code{se} is 0.}
#'   with the attributes \code{overdose_cutoff} and \code{conf_level}.
#'
#' @details
#'   With \code{paired = TRUE} the i-th patient of the dose escalation in the
#'   k-th trial has the same latent variables in every design: a uniform
#'   variate that gives a DLT at every dose whose DLT probability is above it,
#'   and likewise for the response, the grades, the pharmacokinetic outcome
#'   and the time to the next arrival. The outcome of the patient then depends
#'   on the design only through the dose. This is the potential outcome
#'   simulation of Sweeting et al. (2025). Backfilled patients have latent
#'   variables of their own, so that a design with backfilling can be paired
#'   with one without. In the same way the second stage of a design and every
#'   subtrial of a drug combination have their own patients.
#'
#'   In the PKBOIN-12 and TITE-PKBOIN-12 designs the DLT and response
#'   probabilities of a patient depend on the simulated pharmacokinetic value
#'   unless \code{pk_effect = 0}. With the default \code{pk_effect = 1} their
#'   patients are therefore not the same as those of the other designs, and
#'   less is gained.
#'
#'   The operating characteristics of one design are not affected: they have
#'   the same distribution, and the same precision, with and without pairing.
#'   What gains is the comparison, and the more so the more often the designs
#'   make the same decisions.
#'
#'   Designs with different seeds, and designs without a seed, are taken as
#'   independent. Designs with the same seed that are not paired are neither
#'   independent nor matched patient by patient, and are refused. The standard
#'   error of a percentage of the patients, which is a ratio of two averages,
#'   comes from the delta method. The intervals use the normal distribution.
#'   They need enough trials in which the designs differ: when two designs
#'   give the same result in every simulated trial, the estimated standard
#'   error is 0, although a rare difference may have been missed.
#'
#'   The 3+3 design can be compared through \code{\link{oc_3p3}}, whose
#'   values are exact, so that the error of the difference is the one of the
#'   other design.
#'
#'   Results of \code{\link{sim_random_scenarios}} are compared scenario by
#'   scenario, for all scenarios and by the position of the correct dose. The
#'   standard error of the difference comes from the differences in the single
#'   scenarios, so that \code{paired} is always \code{TRUE}, and
#'   \code{se_independent} is the standard error for designs that are simulated
#'   over different scenarios. With \code{paired = TRUE} in
#'   \code{\link{sim_random_scenarios}}, the designs treat the same simulated
#'   patients as well. Scenarios without a correct dose for one of the two
#'   designs do not count for \code{pct_correct}, so that \code{value} can then
#'   differ from the result of \code{\link{oc_compare}}. The correlation is
#'   taken over the scenarios, within the levels of the correct dose when they
#'   took turns (\code{balanced = TRUE}).
#'
#' @references
#'   Sweeting, M., Slade, D., Jackson, D. and Brock, K. (2025). Potential
#'   outcome simulation for efficient head-to-head comparison of adaptive
#'   dose-finding designs. Biometrics, 81, ujaf012.
#'   \doi{10.1093/biomtc/ujaf012}
#'
#' @examples
#' # How much does a stricter elimination rule change the BOIN design?
#' scen <- list(
#'   "Scenario 1" = c(0.05, 0.12, 0.30, 0.45, 0.60),
#'   "Scenario 2" = c(0.30, 0.45, 0.55, 0.65, 0.75)
#' )
#' truth <- oc_scenarios(scen, target = 0.30)
#' boin <- sim_boin_multi(target = 0.30, scenarios = scen, n_cohort = 10,
#'                        cohort_size = 3, n_trials = 500, seed = 1,
#'                        keep_trials = TRUE, paired = TRUE)
#' strict <- sim_boin_multi(target = 0.30, scenarios = scen, n_cohort = 10,
#'                          cohort_size = 3, n_trials = 500, seed = 1,
#'                          extrasafe = TRUE, keep_trials = TRUE,
#'                          paired = TRUE)
#' oc_difference(BOIN = boin, "BOIN, extra safe" = strict, truth = truth)
#'
#' @seealso \code{\link{oc_compare}}, \code{\link{oc_scenarios}},
#'   \code{\link{sim_random_scenarios}}, \code{\link{print.oc_difference}},
#'   \code{\link{plot.oc_difference}}
#'
#' @export
oc_difference <- function(..., truth, reference = 1, overdose_cutoff = NULL,
                          conf_level = 0.95) {
  random <- random_oc_collect(list(...))
  if (!is.null(random)) {
    if (!missing(truth) || !is.null(overdose_cutoff)) {
      stop("'truth' and 'overdose_cutoff' belong in sim_random_scenarios()",
           call. = FALSE)
    }
    check_scalar_prob(conf_level, "conf_level")
    reference <- oc_reference(reference, random$designs)
    return(random_oc_difference(random, reference, conf_level))
  }
  if (missing(truth) || !inherits(truth, "oc_scenarios") ||
      is.null(attr(truth, "type"))) {
    stop("'truth' must be the result of oc_scenarios()", call. = FALSE)
  }
  if (is.null(overdose_cutoff)) overdose_cutoff <- attr(truth, "tox_limit")
  check_scalar_prob(overdose_cutoff, "overdose_cutoff")
  check_scalar_prob(conf_level, "conf_level")
  sets <- oc_collect(list(...))
  oc_check_truth(truth, sets)
  designs <- vapply(sets, function(z) z$design, character(1))
  reference <- oc_reference(reference, designs)

  ref <- sets[[reference]]
  metrics <- names(oc_metric_labels())
  z_value <- stats::qnorm(1 - (1 - conf_level) / 2)
  std_error <- function(m) {
    if (is.null(m)) return(rep(0, length(metrics)))
    apply(m, 2L, stats::sd) / sqrt(nrow(m))
  }

  rows <- list()
  for (s in names(ref$scenarios)) {
    of_ref <- oc_contributions(
      ref, s, oc_truth_cells(ref, s, truth, overdose_cutoff)
    )
    for (set in sets[-reference]) {
      if (!s %in% names(set$scenarios)) {
        stop("design '", set$design, "' has no scenario '", s, "'",
             call. = FALSE)
      }
      of_set <- oc_contributions(
        set, s, oc_truth_cells(set, s, truth, overdose_cutoff)
      )
      paired <- oc_is_paired(set$results[[s]], ref$results[[s]],
                             c(set$design, ref$design))
      se_independent <- sqrt(std_error(of_set$trial)^2 +
                               std_error(of_ref$trial)^2)
      se <- se_independent
      correlation <- efficiency <- rep(NA_real_, length(metrics))
      if (paired) {
        se <- std_error(of_set$trial - of_ref$trial)
        for (k in seq_along(metrics)) {
          both <- cbind(of_set$trial[, k], of_ref$trial[, k])
          if (!anyNA(both) && all(apply(both, 2L, stats::sd) > 0)) {
            correlation[k] <- stats::cor(both)[1L, 2L]
          }
        }
        some <- !is.na(se) & se > 0
        efficiency[some] <- (se_independent[some] / se[some])^2
      }
      difference <- of_set$value - of_ref$value
      se[is.na(difference)] <- NA_real_
      se_independent[is.na(difference)] <- NA_real_
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = s, design = set$design, reference = ref$design,
        metric = metrics, value = of_set$value,
        value_reference = of_ref$value, difference = difference, se = se,
        lower = difference - z_value * se, upper = difference + z_value * se,
        paired = paired, se_independent = se_independent,
        correlation = correlation, efficiency = efficiency,
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  out$scenario <- droplevels(factor(out$scenario,
                                    levels = levels(truth$scenario)))
  out$design <- factor(out$design, levels = designs[-reference])
  rownames(out) <- NULL
  structure(out, class = c("oc_difference", "data.frame"),
            overdose_cutoff = overdose_cutoff, conf_level = conf_level)
}
