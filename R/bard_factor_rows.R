#' Second-Stage Outcome Model of BARD for All Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_bard}}. The quantities of
#'   \code{bard_factors()} as matrices with one row per scenario. With a single
#'   scenario they are the values of \code{bard_factors()}; with several, the
#'   intercepts of all doses are found together by bisection.
#'
#' @param factors Result of \code{bard_factors()} for the first scenario.
#' @param p_true,p_resp,resp_cor,effects,prob As in \code{bard_factors()}.
#'
#' @return
#'   List with the components of \code{factors} except \code{intercept}; all
#'   but \code{profile_cum} are matrices.
#'
#' @noRd
bard_factor_rows <- function(factors, p_true, p_resp, resp_cor, effects,
                             prob) {
  vary <- c("cum_resp", "cum_no_resp", "p_resp", "p_dlt_resp",
            "p_dlt_no_resp")
  tox <- scenario_rows(p_true)
  resp <- scenario_rows(p_resp)
  if (nrow(tox) == 1L) {
    out <- lapply(factors[vary], matrix, nrow = 1L)
    return(c(factors["profile_cum"], out))
  }

  n_scenarios <- nrow(tox)
  n_doses <- ncol(tox)
  k <- length(effects)
  id <- 0:(2^k - 1)
  has <- outer(id, seq_len(k) - 1L, function(i, j) (i %/% 2^j) %% 2)
  profile_prob <- apply(has, 1L, function(z) {
    prod(ifelse(z == 1, prob, 1 - prob))
  })
  shift <- as.numeric(has %*% effects)
  n_profiles <- length(shift)

  # Pr(response) with the intercept b, minus the wanted probability, increases
  # with b, and the root lies between the two ends.
  p <- as.vector(resp)
  low <- stats::qlogis(p) - max(shift)
  high <- stats::qlogis(p) - min(shift)
  inside <- p > 0 & p < 1
  if (max(shift) - min(shift) >= 1e-12) {
    for (step in seq_len(60L)) {
      mid <- (low + high) / 2
      value <- 0
      for (z in seq_len(n_profiles)) {
        value <- value + profile_prob[z] * stats::plogis(mid + shift[z])
      }
      up <- inside & value < p
      low[up] <- mid[up]
      high[inside & !up] <- mid[inside & !up]
    }
  }
  intercept <- low
  intercept[inside] <- (low[inside] + high[inside]) / 2

  # Scenario by profile by dose
  layout <- c(n_scenarios, n_profiles, n_doses)
  by_profile <- array(0, layout)
  for (z in seq_len(n_profiles)) {
    by_profile[, z, ] <- stats::plogis(intercept + shift[z])
  }
  cumulate <- function(weight) {
    out <- weight
    for (z in seq_len(n_profiles)) {
      out[, z, ] <- weight[, z, ] * profile_prob[z]
    }
    total <- out[, 1L, , drop = FALSE]
    for (z in seq_len(n_profiles)[-1L]) {
      total <- total + out[, z, , drop = FALSE]
    }
    none <- total <= 0
    for (z in seq_len(n_profiles)) {
      share <- out[, z, , drop = FALSE] / total
      # Outcomes that cannot occur keep the distribution of all patients.
      share[none] <- profile_prob[z]
      before <- if (z > 1L) out[, z - 1L, , drop = FALSE] else 0
      out[, z, ] <- before + share
    }
    matrix(out, nrow = n_scenarios)
  }

  both <- tox * resp
  if (resp_cor != 0) {
    both[] <- vapply(seq_along(both), function(j) {
      oc_bivariate_normal(tox[j], resp[j], resp_cor)
    }, numeric(1))
  }
  p_dlt_resp <- p_dlt_no_resp <- tox
  some <- resp > 0
  p_dlt_resp[some] <- both[some] / resp[some]
  some <- resp < 1
  p_dlt_no_resp[some] <- (tox[some] - both[some]) / (1 - resp[some])

  list(profile_cum = factors$profile_cum, cum_resp = cumulate(by_profile),
       cum_no_resp = cumulate(1 - by_profile),
       p_resp = matrix(by_profile, nrow = n_scenarios),
       p_dlt_resp = p_dlt_resp, p_dlt_no_resp = p_dlt_no_resp)
}
