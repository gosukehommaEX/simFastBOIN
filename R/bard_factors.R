#' Patient Profiles of the Prognostic Factors of BARD
#'
#' @description
#'   Internal helper of \code{\link{sim_bard}}. The prognostic factors are
#'   independent and binary, and act on the response through a logistic model
#'   with an intercept for every dose. The intercepts are solved so that the
#'   average over the patients is the response probability of the dose.
#'
#' @param p_true Numeric vector of DLT probabilities.
#' @param p_resp Numeric vector of response probabilities.
#' @param resp_cor Numeric scalar, correlation of the Gaussian copula.
#' @param effects Numeric vector, log odds ratios of the factors.
#' @param prob Numeric vector, probability that a patient has each factor.
#'
#' @return
#'   A list with \code{intercept}, the intercept of every dose, and the
#'   probabilities that the compiled code needs, by dose and profile. The k-th
#'   binary digit of the number of a profile, from 0, is the k-th factor.
#'
#' @noRd
bard_factors <- function(p_true, p_resp, resp_cor, effects, prob) {
  k <- length(effects)
  id <- 0:(2^k - 1)
  has <- outer(id, seq_len(k) - 1L, function(i, j) (i %/% 2^j) %% 2)
  profile_prob <- apply(has, 1L, function(z) {
    prod(ifelse(z == 1, prob, 1 - prob))
  })
  shift <- as.numeric(has %*% effects)

  # The root lies between the logit of p shifted by the smallest and by the
  # largest linear predictor.
  intercept <- vapply(p_resp, function(p) {
    if (p <= 0) return(-Inf)
    if (p >= 1) return(Inf)
    if (max(shift) - min(shift) < 1e-12) return(stats::qlogis(p) - shift[1L])
    stats::uniroot(
      function(b) sum(profile_prob * stats::plogis(b + shift)) - p,
      lower = stats::qlogis(p) - max(shift) - 1e-6,
      upper = stats::qlogis(p) - min(shift) + 1e-6, tol = 1e-13
    )$root
  }, numeric(1))

  # Dose by profile
  resp <- t(vapply(intercept, function(b) stats::plogis(b + shift),
                   numeric(length(shift))))
  given <- function(weight) {
    # Doses at which the outcome cannot occur keep the distribution of all
    # patients, which is then never used.
    out <- sweep(weight, 2L, profile_prob, "*")
    total <- rowSums(out)
    out[total <= 0, ] <- rep(profile_prob, each = sum(total <= 0))
    out / rowSums(out)
  }
  cumulate <- function(m) as.numeric(apply(m, 1L, cumsum))

  both <- vapply(seq_along(p_true), function(j) {
    if (resp_cor == 0) p_true[j] * p_resp[j] else
      oc_bivariate_normal(p_true[j], p_resp[j], resp_cor)
  }, numeric(1))

  list(
    intercept = intercept,
    profile_cum = cumsum(profile_prob),
    cum_resp = cumulate(given(resp)),
    cum_no_resp = cumulate(given(1 - resp)),
    p_resp = as.numeric(t(resp)),
    p_dlt_resp = ifelse(p_resp > 0, both / p_resp, p_true),
    p_dlt_no_resp = ifelse(p_resp < 1, (p_true - both) / (1 - p_resp), p_true)
  )
}
