#' Decision Boundaries of the iBOIN-ET Design
#'
#' @description
#'   Tabulate the boundaries of the iBOIN-ET design of Zhao, Liu and Takeda
#'   (2023), which brings prior information on the DLT and response
#'   probabilities of every dose into the BOIN-ET design. The prior
#'   information is a pair of skeletons, the prior DLT probability and the
#'   prior response probability of each dose, and a prior effective sample
#'   size (PESS), the number of patients the prior is worth. The boundaries
#'   depend on the dose and on the number of patients treated there.
#'
#' @param target
#'   Numeric scalar. Target DLT probability, for example 0.30.
#'
#' @param target_resp
#'   Numeric scalar. Target response probability, for example 0.50.
#'
#' @param skeleton
#'   Numeric vector. Prior DLT probability at each dose, strictly between 0
#'   and 1.
#'
#' @param skeleton_resp
#'   Numeric vector of the same length as \code{skeleton}. Prior response
#'   probability at each dose, strictly between 0 and 1.
#'
#' @param prior_ess
#'   Whole number or vector of whole numbers, one per dose. Prior effective
#'   sample size. A value of 0 gives the boundaries of the BOIN-ET design at
#'   that dose.
#'
#' @param max_n
#'   Integer scalar. Largest number of patients that can be treated at a
#'   single dose, which is the number of columns of the resulting tables.
#'
#' @param method
#'   Character scalar. \code{"joint"} (the default) for the J-iBOIN-ET
#'   design, whose boundaries minimize the joint probability of an incorrect
#'   decision, or \code{"marginal"} for the M-iBOIN-ET design, whose
#'   boundaries minimize the probabilities of an incorrect decision for
#'   toxicity and for efficacy separately.
#'
#' @param robust
#'   Logical scalar. Use the robust prior of the article: when the number of
#'   the prior OBD is at least half the number of doses, the doses above it
#'   get a prior effective sample size of 0. Defaults to \code{FALSE}.
#'
#' @param p_saf
#'   Numeric scalar or \code{NULL}. Highest DLT probability deemed
#'   subtherapeutic. Defaults to \code{0.1 * target}.
#'
#' @param p_tox
#'   Numeric scalar or \code{NULL}. Lowest DLT probability deemed overly
#'   toxic. Defaults to \code{1.4 * target}.
#'
#' @param p_saf_resp
#'   Numeric scalar or \code{NULL}. Highest response probability deemed
#'   subtherapeutic. Defaults to \code{0.6 * target_resp}.
#'
#' @return
#'   An object of class \code{iboin_et_boundary}, which is a list with
#'   components
#'   \item{prior}{Array of the prior probabilities of the six hypotheses: DLT
#'     probability equal to \code{p_saf}, \code{target} or \code{p_tox}, by
#'     response probability equal to \code{p_saf_resp} or \code{target_resp},
#'     by dose.}
#'   \item{n}{Number of patients, 1 to \code{max_n}.}
#'   \item{b_esc}{Integer matrix, doses by numbers of patients. The number of
#'     DLTs up to which the observed DLT rate counts as at most
#'     \code{lambda1}.}
#'   \item{b_deesc}{Integer matrix. De-escalate when the number of DLTs
#'     reaches this value; a value above the number of patients means that no
#'     number of DLTs de-escalates.}
#'   \item{b_resp}{Integer matrix. The number of responses up to which the
#'     observed response rate counts as at most \code{eta1}.}
#'   \item{lambda1, lambda2, eta1}{Numeric matrices of the boundaries of the
#'     rates; see the details for those of the J-iBOIN-ET design.}
#'   \item{searched}{Logical matrix marking the toxicity boundaries of the
#'     M-iBOIN-ET design found by search rather than by the closed form.}
#'   \item{prior_ess}{The prior effective sample sizes used, after the
#'     robust prior has been applied.}
#'   \item{prior_obd}{The prior OBD: the dose with the highest prior response
#'     probability among those up to the prior MTD, the dose whose prior DLT
#'     probability is closest to \code{target}.}
#'   \item{base}{The \code{\link{boin_et_boundary}} object of the design
#'     without prior information.}
#'   together with the design parameters used.
#'
#' @details
#'   At a dose with \code{n} patients, \code{y} DLTs and \code{x} responses
#'   the design de-escalates when \code{y >= b_deesc}. Otherwise it stays
#'   when \code{x > b_resp}, escalates when \code{y <= b_esc} and
#'   \code{x <= b_resp}, and in the remaining case chooses among the dose and
#'   its neighbors as the BOIN-ET design does; see
#'   \code{\link{boin_et_decision_table}}.
#'
#'   The BOIN-ET design chooses its boundaries to minimize the probability of
#'   an incorrect decision under six point hypotheses with equal prior
#'   probabilities. The iBOIN-ET design derives the prior probabilities at
#'   each dose from the skeletons and the PESS: the posterior probabilities
#'   of the hypotheses given \code{x} DLTs and \code{y} responses among
#'   \code{prior_ess} patients, averaged over the binomial distributions with
#'   the skeleton values as probabilities.
#'
#'   For the J-iBOIN-ET design the boundaries are integers: every value of
#'   \code{lambda1}, \code{lambda2} and \code{eta1} inside the open intervals
#'   (1) to (3) of the article gives the same decisions, and the intervals
#'   that minimize the joint probability of an incorrect decision are found
#'   by going through all of them, with \code{lambda1} between \code{p_saf}
#'   and \code{target}, \code{lambda2} between \code{target} and
#'   \code{p_tox}, and \code{eta1} between \code{p_saf_resp} and
#'   \code{target_resp}. \code{lambda1}, \code{lambda2} and \code{eta1} hold
#'   the end of the interval that the article recommends for the position of
#'   the dose relative to the prior OBD. The end does not itself belong to
#'   the interval, so compare the counts with \code{b_esc}, \code{b_deesc}
#'   and \code{b_resp}, not the rates with these values. The probability of
#'   an incorrect decision is the formula of Appendix A.1, which takes
#'   \code{Bin(n * lambda2 - 1)} for the probability of a DLT rate below
#'   \code{lambda2}, as for the BOIN-ET design. When \code{n * lambda2} is not
#'   a whole number this is slightly less than the probability of the decision
#'   rule itself; the formula is kept, because Table 2 of the article follows
#'   it.
#'
#'   For the M-iBOIN-ET design the boundaries are the closed forms of the
#'   article. They are not restricted to the ranges above, and where they are
#'   negative an observed rate of zero still counts as at most the boundary;
#'   Table 2 (C2) of the article shows an escalation without DLT and response
#'   where \code{lambda1} is -0.004. For the same reason a dose is never
#'   de-escalated without a DLT. Where the closed form gives \code{lambda1 >
#'   lambda2}, the pair of integer boundaries with the smallest probability
#'   of an incorrect decision for toxicity is used, as in
#'   \code{\link{iboin_boundary}}.
#'
#'   A dose with a PESS of 0 uses the boundaries of
#'   \code{\link{boin_et_boundary}} under both methods, because the article
#'   states that iBOIN-ET is identical to BOIN-ET when the PESS is 0. The
#'   article recommends a PESS between one half of and the whole number of
#'   patients per dose, for example 3 to 6 for 30 patients and 5 doses.
#'
#' @references
#'   Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
#'   information to improve dose optimization design with toxicity and
#'   efficacy endpoints: iBOIN-ET. Pharmaceutical Statistics, 22(3), 440-460.
#'   \doi{10.1002/pst.2281}
#'
#'   Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian optimal
#'   interval design for dose finding based on both efficacy and toxicity
#'   outcomes. Pharmaceutical Statistics, 17(4), 383-395.
#'   \doi{10.1002/pst.1864}
#'
#' @examples
#' # Scenario 1 of Zhao, Liu and Takeda (2023)
#' bd <- iboin_et_boundary(
#'   target = 0.30, target_resp = 0.50,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, max_n = 30
#' )
#' print(bd, cohort_size = 3)
#'
#' # The boundaries with 6 patients behind Table 2 of the article
#' bd$b_deesc[, "6"]
#' iboin_et_boundary(
#'   target = 0.30, target_resp = 0.50,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, max_n = 6, method = "marginal"
#' )$b_deesc[, "6"]
#'
#' @seealso \code{\link{print.iboin_et_boundary}},
#'   \code{\link{plot.iboin_et_boundary}}, \code{\link{sim_iboin_et}},
#'   \code{\link{boin_et_boundary}}, \code{\link{iboin_boundary}}
#'
#' @export
iboin_et_boundary <- function(target, target_resp, skeleton, skeleton_resp,
                              prior_ess, max_n,
                              method = c("joint", "marginal"),
                              robust = FALSE, p_saf = NULL, p_tox = NULL,
                              p_saf_resp = NULL) {

  method <- match.arg(method)
  check_count(max_n, "max_n", 1L)
  base <- boin_et_boundary(target, target_resp, p_saf = p_saf, p_tox = p_tox,
                           p_saf_resp = p_saf_resp)
  par <- base[c("target", "target_resp", "p_saf", "p_tox", "p_saf_resp")]
  prior <- iboin_et_prior(par, skeleton, skeleton_resp, prior_ess,
                          robust = robust)

  n_doses <- length(skeleton)
  n <- seq_len(max_n)
  shape <- list(paste0("DL", seq_len(n_doses)), as.character(n))
  fields <- c("esc", "deesc", "resp", "lambda1", "lambda2", "eta1",
              "searched")
  tab <- array(0, c(n_doses, length(n), length(fields)),
               dimnames = c(shape, list(fields)))

  for (j in seq_len(n_doses)) {
    for (k in n) {
      found <- if (prior$prior_ess[j] == 0L) {
        rate <- (0:k) / k
        c(esc = sum(rate <= base$lambda1) - 1,
          deesc = sum(rate < base$lambda2),
          resp = sum(rate <= base$eta1) - 1,
          lambda1 = base$lambda1, lambda2 = base$lambda2, eta1 = base$eta1)
      } else if (method == "joint") {
        iboin_et_joint(k, prior$prob[, , j], par, j - prior$prior_obd)
      } else {
        iboin_et_marginal(k, prior$prob[, , j], par)
      }
      tab[j, k, names(found)] <- found
    }
  }

  layer <- function(name, mode = "double") {
    out <- matrix(tab[, , name], n_doses, length(n), dimnames = shape)
    storage.mode(out) <- mode
    out
  }

  structure(
    list(
      prior = prior$prob,
      n = n,
      b_esc = layer("esc", "integer"),
      b_deesc = layer("deesc", "integer"),
      b_resp = layer("resp", "integer"),
      lambda1 = layer("lambda1"),
      lambda2 = layer("lambda2"),
      eta1 = layer("eta1"),
      searched = layer("searched", "logical"),
      skeleton = skeleton,
      skeleton_resp = skeleton_resp,
      prior_ess = prior$prior_ess,
      prior_ess_input = prior$prior_ess_input,
      prior_obd = prior$prior_obd,
      method = method,
      robust = robust,
      target = par$target,
      target_resp = par$target_resp,
      p_saf = par$p_saf,
      p_tox = par$p_tox,
      p_saf_resp = par$p_saf_resp,
      base = base
    ),
    class = "iboin_et_boundary"
  )
}
