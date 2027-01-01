#' Random Dose-Toxicity Scenarios
#'
#' @description
#'   Generate many dose-toxicity scenarios at random, to compare designs on
#'   average over scenarios that nobody has selected by hand. The dose level of
#'   the maximum tolerated dose (MTD) is spread evenly over the doses, and the
#'   DLT probabilities are drawn around it. The result goes to
#'   \code{\link{sim_random_scenarios}}.
#'
#' @param n_scenarios
#'   Integer scalar. Number of scenarios.
#'
#' @param n_doses
#'   Integer scalar. Number of doses, at least 2.
#'
#' @param target
#'   Numeric scalar. Target DLT probability. The MTD is the dose whose DLT
#'   probability is closest to it.
#'
#' @param method
#'   Character scalar. \code{"uniform"} (the default) is the pseudo-uniform
#'   algorithm of Clertant and O'Quigley (2017) and \code{"probit"} the
#'   algorithm of Paoletti and colleagues (2004) in the form of Liu and Yuan
#'   (2015); see the details.
#'
#' @param mtd
#'   Integer vector. The dose levels at which the MTD can lie. Defaults to
#'   \code{NULL}, all doses.
#'
#' @param balanced
#'   Logical scalar. With \code{TRUE} (the default) the levels in \code{mtd}
#'   take turns, so that their numbers of scenarios differ by one at most. With
#'   \code{FALSE} the level is drawn at random for every scenario, as the
#'   articles describe it. The averages estimate the same quantities, with a
#'   smaller error when \code{balanced} is \code{TRUE}.
#'
#' @param max_distance
#'   Numeric scalar or \code{NULL}. Only with \code{method = "uniform"}: the
#'   largest distance between the target and the DLT probability of the MTD.
#'   Defaults to \code{NULL}, no limit.
#'
#' @param step_range
#'   Numeric vector of length two or \code{NULL}. Only with
#'   \code{method = "uniform"}: limits of the differences in DLT probability
#'   between the MTD and the doses next to it. Defaults to \code{NULL}, no
#'   limits.
#'
#' @param mean_step
#'   Numeric scalar. Only with \code{method = "probit"}: the average
#'   difference in DLT probability between the MTD and each of the doses next
#'   to it. Defaults to 0.10, and cannot exceed the target. When it is close to
#'   the target, the DLT probabilities of the doses below the MTD are almost 0,
#'   so that a target near 0.10 needs a smaller value. It is not used when
#'   \code{mu} is given.
#'
#' @param mu
#'   Numeric vector of length two or \code{NULL}. Only with
#'   \code{method = "probit"}: the means of the normal variates for the doses
#'   below and above the MTD. Defaults to \code{NULL}, the means that give
#'   \code{mean_step}.
#'
#' @param sigma
#'   Numeric vector of length two. Only with \code{method = "probit"}: the
#'   standard deviations of the errors of the MTD and of the other doses on
#'   the probit scale. Defaults to \code{c(0.05, 0.35)}, the values of Liu and
#'   Yuan (2015).
#'
#' @param seed
#'   Integer scalar or \code{NULL}. Random seed; the state of the random
#'   number generator is restored on exit. Defaults to 123. Use \code{NULL} to
#'   continue the current random number stream.
#'
#' @return
#'   An object of class \code{random_scenarios}, a list with \code{p_true}, a
#'   matrix of DLT probabilities with one row per scenario and one column per
#'   dose, \code{mtd}, the level of the MTD of every scenario, and the
#'   settings. It has \code{print()} and \code{plot()} methods, and
#'   \code{\link[=as.list.random_scenarios]{as.list()}} turns scenarios into
#'   the list that the \code{_multi} functions and \code{\link{oc_scenarios}}
#'   take.
#'
#' @details
#'   With \code{method = "uniform"}, a scenario with \eqn{J} doses and the MTD
#'   at level \eqn{k} is made in two steps:
#'   \enumerate{
#'     \item Draw \eqn{M} from a Beta(max(\eqn{J - k}, 0.5), 1) distribution and
#'       set the upper bound \eqn{B = \phi + (1 - \phi) M}{B = phi +
#'       (1 - phi) M}, where \eqn{\phi}{phi} is the target.
#'     \item Draw \eqn{J} DLT probabilities from the uniform distribution on
#'       (0, \eqn{B}) and sort them, until level \eqn{k} is the MTD.
#'   }
#'   Zhou and colleagues (2021) and Fu and colleagues (2025) describe the
#'   algorithm in this form. The DLT probability of the MTD can be far from the
#'   target. Zhou and colleagues (2021) therefore asked for a value within 0.05
#'   of the target that differs from those of the next doses by 0.05 to 0.30,
#'   which is \code{max_distance = 0.05} and
#'   \code{step_range = c(0.05, 0.30)}. The program of Fu and colleagues (2025)
#'   uses the first condition. With \code{max_distance} alone, step 2 is
#'   repeated until the condition holds, as in this program. With
#'   \code{step_range}, both steps are repeated until all conditions hold,
#'   because no scenario may exist for a given \eqn{B}.
#'
#'   With \code{method = "probit"}, the DLT probability of the MTD is
#'   \eqn{\Phi(z)}{Phi(z)} with a normal variate \eqn{z} around the normal
#'   quantile of the target. Every other dose lies a squared normal variate away
#'   from its neighbor on the same scale, and the MTD stays the dose closest to
#'   the target. Unless \code{mu} is given, the means of these variates are
#'   chosen so that the steps to the doses next to the MTD, below and above it,
#'   both have the average size \code{mean_step}. Liu and Yuan (2015) used
#'   average differences around the target of 0.07, 0.10 and 0.15 and give
#'   neither the means nor an exact definition of this average.
#'
#' @references
#'   Clertant, M. and O'Quigley, J. (2017). Semiparametric dose finding
#'   methods. Journal of the Royal Statistical Society: Series B, 79,
#'   1487-1508. \doi{10.1111/rssb.12229}
#'
#'   Fu, C., Zhou, S. and Lee, J. J. (2025). Posterior predictive design for
#'   phase I clinical trials. Journal of the American Statistical Association,
#'   120, 2646-2657. \doi{10.1080/01621459.2025.2484044}
#'
#'   Liu, S. and Yuan, Y. (2015). Bayesian optimal interval designs for phase I
#'   clinical trials. Journal of the Royal Statistical Society: Series C, 64,
#'   507-523. \doi{10.1111/rssc.12089}
#'
#'   Paoletti, X., O'Quigley, J. and Maccario, J. (2004). Design efficiency in
#'   dose finding studies. Computational Statistics and Data Analysis, 45,
#'   197-214. \doi{10.1016/S0167-9473(02)00323-7}
#'
#'   Zhou, Y., Lee, J. J., Wang, S., Bailey, S. and Yuan, Y. (2021).
#'   Incorporating historical information to improve phase I clinical trials.
#'   Pharmaceutical Statistics, 20, 1017-1034. \doi{10.1002/pst.2121}
#'
#' @seealso \code{\link{sim_random_scenarios}},
#'   \code{\link{random_tox_resp_scenarios}},
#'   \code{\link{plot.random_scenarios}}
#'
#' @examples
#' scenarios <- random_tox_scenarios(n_scenarios = 1000, n_doses = 5,
#'                                   target = 0.30)
#' scenarios
#'
#' # Clearer differences between the doses
#' random_tox_scenarios(n_scenarios = 1000, n_doses = 5, target = 0.30,
#'                      max_distance = 0.05, step_range = c(0.05, 0.30))
#'
#' @export
random_tox_scenarios <- function(n_scenarios, n_doses, target,
                                 method = c("uniform", "probit"), mtd = NULL,
                                 balanced = TRUE, max_distance = NULL,
                                 step_range = NULL, mean_step = 0.10,
                                 mu = NULL, sigma = c(0.05, 0.35),
                                 seed = 123) {

  call_expr <- match.call()
  method <- match.arg(method)
  check_count(n_scenarios, "n_scenarios", 1L)
  check_count(n_doses, "n_doses", 2L)
  check_scalar_prob(target, "target")
  check_flag(balanced, "balanced")
  settings <- list(method = method, target = target, balanced = balanced)

  if (method == "uniform") {
    if (!missing(mean_step) || !missing(mu) || !missing(sigma)) {
      stop("'mean_step', 'mu' and 'sigma' are for method = \"probit\"",
           call. = FALSE)
    }
    if (!is.null(max_distance)) {
      check_scalar_prob(max_distance, "max_distance")
    }
    if (!is.null(step_range) &&
        (!is.numeric(step_range) || length(step_range) != 2L ||
         any(!is.finite(step_range)) || step_range[1L] < 0 ||
         step_range[1L] >= step_range[2L])) {
      stop("'step_range' must hold a lower limit of at least 0 and a larger ",
           "upper limit", call. = FALSE)
    }
    settings$max_distance <- max_distance
    settings$step_range <- step_range
  } else {
    if (!is.null(max_distance) || !is.null(step_range)) {
      stop("'max_distance' and 'step_range' are for method = \"uniform\"",
           call. = FALSE)
    }
    check_scalar_prob(mean_step, "mean_step")
    if (!is.numeric(sigma) || length(sigma) != 2L ||
        any(!is.finite(sigma)) || any(sigma < 0)) {
      stop("'sigma' must hold two standard deviations", call. = FALSE)
    }
    # The mirror image of the MTD must be a probability.
    if (2 * target - stats::pnorm(stats::qnorm(target) + 6 * sigma[1L]) <= 0 ||
        2 * target - stats::pnorm(stats::qnorm(target) - 6 * sigma[1L]) >= 1) {
      stop("'sigma[1]' is too large for this 'target'", call. = FALSE)
    }
    if (is.null(mu)) {
      mu <- random_probit_means(target, mean_step, sigma)
      settings$mean_step <- mean_step
    } else if (!missing(mean_step)) {
      stop("give 'mean_step' or 'mu', not both", call. = FALSE)
    } else if (!is.numeric(mu) || length(mu) != 2L || any(!is.finite(mu))) {
      stop("'mu' must hold two finite numbers", call. = FALSE)
    }
    settings$mu <- mu
    settings$sigma <- sigma
  }

  if (!is.null(seed)) {
    old_seed <- get_random_seed()
    on.exit(restore_random_seed(old_seed), add = TRUE)
    set.seed(random_seeds(seed, 1L))
  }
  at <- random_positions(n_scenarios, n_doses, mtd, balanced, "mtd")
  p_true <- if (method == "uniform") {
    random_tox_uniform_cpp(
      at, as.integer(n_doses), target,
      if (is.null(max_distance)) 1 else max_distance,
      as.numeric(step_range), max_draws = 1e6
    )
  } else {
    random_tox_probit_cpp(at, as.integer(n_doses), target, sigma[1L],
                          mu[1L], sigma[2L], mu[2L], sigma[2L])
  }
  settings$seed <- seed
  new_random_scenarios(p_true, NULL, at, NULL, settings, call_expr)
}
