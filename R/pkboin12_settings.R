#' Settings of the PKBOIN-12 Simulations
#'
#' @description
#'   Internal helper of \code{\link{pkboin12_simulate}} and
#'   \code{\link{tite_pkboin12_simulate}}. Check the design parameters and
#'   the scenario, and collect them for the C++ engine and for the result.
#'
#' @param target,target_resp,p_true,p_resp,pk_true,pk_target,n_cohort
#'   See \code{\link{pkboin12_simulate}}.
#' @param cohort_size,n_trials,start_dose,n_earlystop,n_earlystop_rule
#'   The same.
#' @param p_saf,p_tox,cutoff_eli,cutoff_eli_resp,psi00,psi11 The same.
#' @param benchmark_weight,utility_prior,n_star,n_explore,tie_break The same.
#' @param pk_low,cutoff_eli_pk,n_eli_pk,pk_cv,pk_effect,resp_cor,seed,paired
#'   The same.
#'
#' @return A list with \code{design} and \code{pk_part}, the lists passed to
#'   C++, \code{boundary} and \code{settings}, components of the result.
#'
#' @noRd
pkboin12_settings <- function(target, target_resp, p_true, p_resp, pk_true,
                              pk_target, n_cohort, cohort_size, n_trials,
                              start_dose, n_earlystop, n_earlystop_rule,
                              p_saf, p_tox, cutoff_eli, cutoff_eli_resp,
                              psi00, psi11, benchmark_weight, utility_prior,
                              n_star, n_explore, tie_break, pk_low,
                              cutoff_eli_pk, n_eli_pk, pk_cv, pk_effect,
                              resp_cor, seed, paired) {

  check_p_true(p_true)
  n_doses <- length(p_true)
  if (!is.numeric(p_resp) || length(p_resp) != n_doses ||
      any(!is.finite(p_resp)) || any(p_resp < 0) || any(p_resp > 1)) {
    stop("'p_resp' must hold one response probability between 0 and 1 ",
         "per dose in 'p_true'", call. = FALSE)
  }
  check_pk_true(pk_true, n_doses)
  check_count(n_cohort, "n_cohort", 1L)
  check_count(n_trials, "n_trials", 1L)
  check_count(start_dose, "start_dose", 1L)
  if (start_dose > n_doses) {
    stop("'start_dose' must not exceed the number of doses in 'p_true'",
         call. = FALSE)
  }
  check_count(n_star, "n_star", 1L)
  check_count(n_explore, "n_explore", 1L)
  check_count(n_eli_pk, "n_eli_pk", 2L)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  check_scalar_prob(cutoff_eli_pk, "cutoff_eli_pk")
  check_scalar_prob(resp_cor, "resp_cor", lower = -1, upper = 1)
  pk_low <- check_pk_target(pk_target, pk_low)
  for (nm in c("pk_cv", "pk_effect")) {
    value <- get(nm)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0) {
      stop("'", nm, "' must be a single non-negative number", call. = FALSE)
    }
  }
  des <- boin12_check_design(target, target_resp, p_saf = p_saf,
                             p_tox = p_tox, psi00 = psi00, psi11 = psi11,
                             benchmark_weight = benchmark_weight,
                             utility_prior = utility_prior)

  cohort_size_vec <- expand_cohort_size(cohort_size, n_cohort)
  max_total_pts <- sum(cohort_size_vec)
  if (!is.null(n_earlystop)) check_count(n_earlystop, "n_earlystop", 1L)
  adm <- boin12_admissible_table(target, target_resp, cutoff_eli,
                                 cutoff_eli_resp, max_total_pts)
  pk_cut <- (pk_target + pk_low) / 2

  list(
    design = list(
      p_true = scenario_rows(p_true),
      p_resp = scenario_rows(p_resp),
      resp_cor = as.numeric(resp_cor),
      cohort_size = cohort_size_vec,
      start_dose = as.integer(start_dose),
      n_earlystop = if (is.null(n_earlystop)) 0L else as.integer(n_earlystop),
      early_stop_simple = as.integer(n_earlystop_rule == "simple"),
      n_star = as.integer(n_star),
      n_explore = as.integer(n_explore),
      tie_random = as.integer(tie_break == "random"),
      lambda_e = des$lambda_e,
      lambda_d = des$lambda_d,
      psi00 = as.numeric(psi00),
      psi11 = as.numeric(psi11),
      alpha = des$utility_prior[1L],
      beta = des$utility_prior[2L],
      u_benchmark = des$u_benchmark / 100,
      max_n = as.integer(max_total_pts),
      tox_ok = adm$tox_ok,
      resp_ok = adm$resp_ok,
      target = as.numeric(target),
      target_resp = as.numeric(target_resp),
      cutoff_eli = as.numeric(cutoff_eli),
      cutoff_eli_resp = as.numeric(cutoff_eli_resp)
    ),
    pk_part = list(
      pk_true = scenario_rows(pk_true),
      pk_cv = as.numeric(pk_cv),
      pk_effect = as.numeric(pk_effect),
      pk_target = as.numeric(pk_target),
      pk_cut = as.numeric(pk_cut),
      cutoff_eli_pk = as.numeric(cutoff_eli_pk),
      n_eli_pk = as.integer(n_eli_pk)
    ),
    boundary = list(lambda_e = des$lambda_e, lambda_d = des$lambda_d,
                    u_low = des$u_low, u_benchmark = des$u_benchmark,
                    pk_cut = pk_cut),
    settings = list(
      target = target,
      target_resp = target_resp,
      p_true = p_true,
      p_resp = p_resp,
      pk_true = pk_true,
      pk_target = pk_target,
      pk_low = pk_low,
      n_cohort = n_cohort,
      cohort_size = cohort_size_vec,
      n_trials = n_trials,
      start_dose = start_dose,
      n_earlystop = n_earlystop,
      n_earlystop_rule = n_earlystop_rule,
      p_saf = des$p_saf,
      p_tox = des$p_tox,
      cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp,
      cutoff_eli_pk = cutoff_eli_pk,
      n_eli_pk = n_eli_pk,
      psi00 = psi00,
      psi11 = psi11,
      benchmark_weight = benchmark_weight,
      utility_prior = des$utility_prior,
      n_star = n_star,
      n_explore = n_explore,
      tie_break = tie_break,
      no_candidate = "nearest",
      explore_from = "any",
      pk_cv = pk_cv,
      pk_effect = pk_effect,
      resp_cor = resp_cor,
      resp_cor_type = "copula",
      max_total_pts = max_total_pts,
      seed = seed,
      paired = paired
    )
  )
}
