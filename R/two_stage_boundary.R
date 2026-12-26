#' Stopping Boundaries of Stage 2 of the Two-Stage BF-BOIN-ET Design
#'
#' @description
#'   Find the numbers of responses and DLTs at which a dose of Stage 2 is
#'   stopped for futility or for efficacy in the seamless two-stage design of
#'   Takeda et al. (2026). The boundaries are those of the Bayesian optimal
#'   phase II design with futility and efficacy stopping (BOP2-FE, Xu et al.,
#'   2025) for a response and a DLT monitored together. They have the highest
#'   power among those that keep the type I error rate.
#'
#' @param h0,h1
#'   Numeric vectors of length 4. Probabilities of the four outcomes of a
#'   patient under the null and under the alternative hypothesis, in the order
#'   response with DLT, response without DLT, DLT without response, and
#'   neither. Each vector must sum to 1.
#'
#' @param looks
#'   Integer vector. Numbers of patients at a dose, from both stages, at which
#'   its data are examined, in increasing order. The last one is the maximum
#'   number of patients at the dose. Defaults to
#'   \code{c(24, 30, 36, 42, 48)}.
#'
#' @param type1_error
#'   Numeric scalar. Highest type I error rate allowed. Defaults to 0.10.
#'
#' @param lambda,gamma,eta
#'   Numeric vectors. Values of the three tuning parameters to be searched,
#'   see Details. A single value of each gives the boundaries of these values
#'   when they keep the type I error rate. Default to the ranges of Takeda et
#'   al. (2026) in steps of 0.01.
#'
#' @param prior
#'   Numeric vector of length 4. Parameters of the Dirichlet prior
#'   distribution of the four probabilities, in the order of \code{h0}.
#'   Defaults to \code{h0}, which carries the information of one patient.
#'
#' @return
#'   An object of class \code{two_stage_boundary}, which is a list with
#'   components
#'   \item{boundary}{Data frame with one row per look: the number of patients
#'     \code{n}, and the boundaries \code{futility_resp} (stop for futility
#'     with at most so many responses), \code{futility_tox} (or with at least
#'     so many DLTs), \code{efficacy_resp} (stop for efficacy with at least so
#'     many responses) and \code{efficacy_tox} (and at most so many DLTs). A
#'     boundary that no number of patients can reach is -1 or \code{n + 1}.}
#'   \item{lambda, gamma, eta}{The tuning parameters found.}
#'   \item{oc}{Matrix with one row per hypothesis: the probability of claiming
#'     efficacy (the type I error rate and the power), the probabilities of
#'     stopping for futility and for efficacy before the last look, and the
#'     expected number of patients.}
#'   \item{h0, h1, type1_error, prior}{The arguments.}
#'   \item{call}{The matched call.}
#'
#' @details
#'   Let \eqn{\phi_1} be the response rate and \eqn{\phi_2} the DLT rate under
#'   \code{h0}. After \eqn{n} of at most \eqn{N} patients the dose is stopped
#'   for futility when the posterior probability of a response rate above
#'   \eqn{\phi_1} or that of a DLT rate below \eqn{\phi_2} is less than
#'   \eqn{C_F(n) = \lambda (n / N)^\gamma}. It is stopped for efficacy when
#'   both are at least
#'   \eqn{C_E(n) = 1 - (1 - \lambda) (n / N)^\eta}. At the last look both
#'   limits are \eqn{\lambda}, so that either efficacy is claimed or not.
#'
#'   Takeda et al. (2026) and the 'BOP2FE' package estimate the type I error
#'   rate and the power by simulation. They are computed exactly here from the
#'   joint distribution of the numbers of responses and DLTs at the looks, so
#'   that the result does not depend on a random seed. The search
#'   uses that the claims of efficacy become rarer with a larger
#'   \code{lambda}, a smaller \code{gamma} or a larger \code{eta}. When
#'   several values have the same highest power, the smallest \code{lambda} is
#'   returned, then the smallest \code{gamma} and the smallest \code{eta}.
#'
#'   The error rate and the power are those of a dose studied alone from the
#'   first patient on. In the two-stage design the doses are selected with
#'   the data of Stage 1, and the operating characteristics of the whole
#'   trial come from \code{\link{sim_two_stage_bf_boin_et}}.
#'
#' @references
#'   Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
#'   two-stage phase I/II trial design with backfill and joint monitoring for
#'   dose optimization. Pharmaceutical Statistics, 25, e70092.
#'   \doi{10.1002/pst.70092}
#'
#'   Xu, X., Hashimoto, A., Yimer, B. B. and Takeda, K. (2026). BOP2-FE:
#'   Bayesian optimal phase II design with futility and efficacy-stopping
#'   boundaries. Journal of Biopharmaceutical Statistics, 36(5),
#'   1100-1117. \doi{10.1080/10543406.2025.2558142}
#'
#' @examples
#' # Looks of the sensitivity analysis of Takeda et al. (2026)
#' two_stage_boundary(
#'   h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
#'   looks = c(18, 24, 30, 36)
#' )
#'
#' @seealso \code{\link{plot.two_stage_boundary}},
#'   \code{\link{sim_two_stage_bf_boin_et}}
#' @export
two_stage_boundary <- function(h0, h1, looks = c(24, 30, 36, 42, 48),
                               type1_error = 0.10,
                               lambda = seq(0, 1, by = 0.01),
                               gamma = seq(0.01, 1, by = 0.01),
                               eta = seq(0.01, 3, by = 0.01), prior = h0) {

  call_expr <- match.call()
  for (nm in c("h0", "h1")) {
    value <- get(nm)
    if (!is.numeric(value) || length(value) != 4L || any(!is.finite(value)) ||
        any(value < 0) || abs(sum(value) - 1) > 1e-8) {
      stop("'", nm, "' must hold four probabilities that sum to 1",
           call. = FALSE)
    }
  }
  if (!is.numeric(prior) || length(prior) != 4L || any(!is.finite(prior)) ||
      any(prior < 0)) {
    stop("'prior' must hold four non-negative numbers", call. = FALSE)
  }
  phi_resp <- h0[1L] + h0[2L]
  phi_tox <- h0[1L] + h0[3L]
  a_resp <- prior[1L] + prior[2L]
  b_resp <- prior[3L] + prior[4L]
  a_tox <- prior[1L] + prior[3L]
  b_tox <- prior[2L] + prior[4L]
  if (min(phi_resp, phi_tox) <= 0 || max(phi_resp, phi_tox) >= 1) {
    stop("the response rate and the DLT rate of 'h0' must lie strictly ",
         "between 0 and 1", call. = FALSE)
  }
  if (min(a_resp, b_resp, a_tox, b_tox) <= 0) {
    stop("'prior' must give a positive weight to patients with and without ",
         "a response, and with and without a DLT", call. = FALSE)
  }
  if (h1[1L] + h1[2L] <= phi_resp || h1[1L] + h1[3L] >= phi_tox) {
    stop("'h1' must have a higher response rate and a lower DLT rate than ",
         "'h0'", call. = FALSE)
  }
  looks <- check_looks(looks, "looks")
  check_scalar_prob(type1_error, "type1_error")
  grids <- list(lambda = lambda, gamma = gamma, eta = eta)
  upper <- c(lambda = 1, gamma = Inf, eta = Inf)
  for (nm in names(grids)) {
    value <- grids[[nm]]
    if (!is.numeric(value) || length(value) == 0L || any(!is.finite(value)) ||
        any(value < 0) || any(value > upper[[nm]])) {
      stop("'", nm, "' must hold ",
           if (nm == "lambda") "values from 0 to 1" else "non-negative values",
           call. = FALSE)
    }
    grids[[nm]] <- sort(unique(as.numeric(value)))
  }

  res <- bop2_fe_search_cpp(
    looks = looks,
    post_resp = lapply(looks, function(n) {
      stats::pbeta(phi_resp, a_resp + 0:n, b_resp + n:0, lower.tail = FALSE)
    }),
    post_tox = lapply(looks, function(n) {
      stats::pbeta(phi_tox, a_tox + 0:n, b_tox + n:0)
    }),
    h0 = as.numeric(h0), h1 = as.numeric(h1), type1 = type1_error,
    lambda = grids$lambda, gamma = grids$gamma, eta = grids$eta
  )
  if (!res$found) {
    stop("no combination of 'lambda', 'gamma' and 'eta' keeps the type I ",
         "error rate of ", format(type1_error), call. = FALSE)
  }

  oc <- rbind(
    h0 = bop2_fe_oc_cpp(looks, res$fut_resp, res$fut_tox, res$eff_resp,
                        res$eff_tox, as.numeric(h0)),
    h1 = bop2_fe_oc_cpp(looks, res$fut_resp, res$fut_tox, res$eff_resp,
                        res$eff_tox, as.numeric(h1))
  )
  structure(
    list(
      boundary = data.frame(
        n = looks, futility_resp = res$fut_resp, futility_tox = res$fut_tox,
        efficacy_resp = res$eff_resp, efficacy_tox = res$eff_tox
      ),
      lambda = res$lambda,
      gamma = res$gamma,
      eta = res$eta,
      oc = oc,
      h0 = h0,
      h1 = h1,
      type1_error = type1_error,
      prior = prior,
      call = call_expr
    ),
    class = "two_stage_boundary"
  )
}
