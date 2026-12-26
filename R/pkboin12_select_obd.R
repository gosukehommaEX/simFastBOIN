#' Select the Optimal Biological Dose of PKBOIN-12 Trials
#'
#' @description
#'   Select the optimal biological dose (OBD) from the final data of one or
#'   more trials of the PKBOIN-12 or TITE-PKBOIN-12 design (Sun and Tu, 2025):
#'   the admissible dose with the highest estimated utility between the
#'   lowest dose with a sufficient exposure and the MTD.
#'
#' @inheritParams boin12_select_obd
#' @inheritParams pkboin12_simulate
#'
#' @param pk_mean
#'   Mean pharmacokinetic (PK) value observed at each dose, of the same shape
#'   as \code{n_pts}. The values of the doses without patients are ignored and
#'   can be \code{NA}.
#'
#' @param pk_excluded
#'   Logical vector or matrix of the same shape as \code{n_pts}, \code{TRUE}
#'   for the doses excluded for their PK values during the trial, or
#'   \code{NULL} (the default) for none.
#'
#' @param pk_min_rule
#'   Character scalar. Lowest dose of the selection: \code{"closest"} (the
#'   default), the dose whose isotonic mean PK value is closest to
#'   \code{pk_target}, as Sun and Tu (2025) write; or \code{"closest_below"},
#'   the closest among the doses whose isotonic mean is below
#'   \code{pk_target}, or the lowest dose tried when there is none, as in the
#'   program of the authors.
#'
#' @return
#'   A list with the components of \code{\link{boin12_select_obd}}, in which
#'   \code{obd}, \code{reason} and \code{utility} have the same meaning, and
#'   \item{lowest_dose}{Integer vector of the lowest dose that could be
#'     selected in each trial, \code{NA} for the trials stopped early.}
#'
#' @details
#'   Only the doses with at least one patient are considered. The DLT rates
#'   are made monotone by isotonic regression with equal weights, and the MTD
#'   is the dose whose estimate is closest to \code{target}. Among doses with
#'   the same estimate it is the highest one when the estimate is not above
#'   \code{target} and the lowest one otherwise, as in BOIN, while
#'   \code{\link{boin12_select_obd}} always takes the highest one. The program
#'   of the authors breaks ties in the same way, but it gives the doses without
#'   patients the rate \code{target} in the isotonic regression, which can
#'   change the MTD, and it always selects a dose. The mean PK values are made
#'   monotone by isotonic regression with the numbers of patients as weights,
#'   and the lowest dose of the selection follows from \code{pk_min_rule}, ties
#'   to the lower dose. When it is above the MTD, the MTD becomes the only
#'   candidate. The OBD is the admissible dose between the two, not excluded for
#'   its PK values, with the highest estimate of the utility, ties to the lower
#'   dose. When there is none, no OBD is selected.
#'
#'   The results of Sun and Tu (2025) follow \code{"closest_below"}. With
#'   \code{"closest"} a dose just below the target exposure is often passed
#'   over for the next higher one, even when its utility is higher.
#'
#' @references
#'   Sun, H. and Tu, J. (2025). PKBOIN-12: A Bayesian optimal interval phase
#'   I/II design incorporating pharmacokinetics outcomes to find the optimal
#'   biological dose. Pharmaceutical Statistics, 24(2), e2444.
#'   \doi{10.1002/pst.2444}
#'
#' @examples
#' pkboin12_select_obd(
#'   n_pts = c(3, 6, 12, 9, 0, 0), n_tox = c(0, 0, 2, 3, 0, 0),
#'   n_resp = c(0, 2, 7, 5, 0, 0),
#'   pk_mean = c(1900, 3800, 5700, 6600, NA, NA), pk_target = 6000,
#'   target = 0.35, target_resp = 0.25
#' )
#'
#' @seealso \code{\link{sim_pkboin12}}, \code{\link{pkboin12_simulate}},
#'   \code{\link{boin12_select_obd}}
#'
#' @export
pkboin12_select_obd <- function(n_pts, n_tox, n_resp, n_tox_resp = NULL,
                                pk_mean, pk_target, target, target_resp,
                                pk_excluded = NULL,
                                pk_min_rule = c("closest", "closest_below"),
                                cutoff_eli = 0.95, cutoff_eli_resp = 0.90,
                                psi00 = 40, psi11 = 60,
                                benchmark_weight = 0.5,
                                utility_prior = c(1, 1),
                                est_method = c("posterior_mean", "observed",
                                               "tail_probability"),
                                early_stop = NULL) {

  pk_min_rule <- match.arg(pk_min_rule)
  est_method <- match.arg(est_method)
  dat <- boin12_check_data(n_pts, n_tox, n_resp, n_tox_resp, psi00, psi11,
                           early_stop)
  des <- boin12_check_design(target, target_resp, psi00 = psi00,
                             psi11 = psi11,
                             benchmark_weight = benchmark_weight,
                             utility_prior = utility_prior)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  check_scalar_prob(cutoff_eli_resp, "cutoff_eli_resp")
  check_pk_target(pk_target)

  if (is.null(dim(pk_mean))) pk_mean <- matrix(pk_mean, nrow = 1L)
  if (!is.numeric(pk_mean) || !identical(dim(pk_mean), dim(dat$n_pts)) ||
      any(!is.finite(pk_mean[dat$n_pts > 0L]))) {
    stop("'pk_mean' must hold one number per dose with patients, in the ",
         "shape of 'n_pts'", call. = FALSE)
  }
  if (is.null(pk_excluded)) pk_excluded <- array(FALSE, dim(dat$n_pts))
  if (is.null(dim(pk_excluded))) {
    pk_excluded <- matrix(pk_excluded, nrow = 1L)
  }
  if (!is.logical(pk_excluded) || anyNA(pk_excluded) ||
      !identical(dim(pk_excluded), dim(dat$n_pts))) {
    stop("'pk_excluded' must be TRUE or FALSE for every dose, in the shape ",
         "of 'n_pts'", call. = FALSE)
  }
  storage.mode(pk_mean) <- "double"

  max_n <- max(dat$n_pts)
  adm <- boin12_admissible_table(target, target_resp, cutoff_eli,
                                 cutoff_eli_resp, max_n)
  res <- pkboin12_select_obd_cpp(
    n_pts = dat$n_pts, n_tox = dat$n_tox, n_resp = dat$n_resp,
    n_tox_resp = dat$n_tox_resp, pk_mean = pk_mean,
    pk_excluded = pk_excluded, early_stop = dat$early_stop,
    design = list(
      target = as.numeric(target), psi00 = as.numeric(psi00),
      psi11 = as.numeric(psi11), alpha = des$utility_prior[1L],
      beta = des$utility_prior[2L], u_benchmark = des$u_benchmark / 100,
      max_n = as.integer(max_n), tox_ok = adm$tox_ok, resp_ok = adm$resp_ok
    ),
    pk_target = as.numeric(pk_target),
    min_rule = match(pk_min_rule, c("closest", "closest_below")) - 1L,
    est = match(est_method, c("posterior_mean", "observed",
                              "tail_probability")) - 1L
  )

  utility <- res$utility
  colnames(utility) <- paste0("DL", seq_len(ncol(utility)))
  list(
    obd = res$obd,
    reason = c("selected", "early_stop", "no_admissible_dose")[
      res$reason + 1L],
    utility = utility,
    lowest_dose = res$lowest_dose
  )
}
