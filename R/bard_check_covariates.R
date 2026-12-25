#' Check the Prognostic Factors of BARD
#'
#' @description
#'   Internal helper of \code{\link{sim_bard}}.
#'
#' @param effects,prob,balanced
#'   The arguments \code{covariate_effects}, \code{covariate_prob} and
#'   \code{covariate_balanced} of \code{\link{sim_bard}}.
#' @param randomization Character scalar.
#'
#' @return \code{prob} with one element per factor.
#'
#' @noRd
bard_check_covariates <- function(effects, prob, balanced, randomization) {
  k <- length(effects)
  if (!is.numeric(effects) || !k %in% 1:10 || any(!is.finite(effects))) {
    stop("'covariate_effects' must hold one finite number per factor, for 1 ",
         "to 10 factors", call. = FALSE)
  }
  if (!is.numeric(prob) || !length(prob) %in% c(1L, k) ||
      any(!is.finite(prob)) || any(prob < 0) || any(prob > 1)) {
    stop("'covariate_prob' must hold one probability, or one per element of ",
         "'covariate_effects'", call. = FALSE)
  }
  if (!is.logical(balanced) || length(balanced) != k || anyNA(balanced)) {
    stop("'covariate_balanced' must hold TRUE or FALSE for each element of ",
         "'covariate_effects'", call. = FALSE)
  }
  if (randomization == "minimization" && !any(balanced)) {
    stop("the minimization needs at least one factor with ",
         "'covariate_balanced' equal to TRUE", call. = FALSE)
  }
  rep_len(as.numeric(prob), k)
}
