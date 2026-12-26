#' Next Subtrial of a BOIN-MC Trial
#'
#' @description
#'   Find the dose combinations of the next subtrial of a trial run with the
#'   BOIN-MC design of Takeda and Kojima (2026), from the data of the finished
#'   subtrials. The rules are those of \code{\link{sim_boin_mc}}, so that a
#'   trial is run with the rules whose operating characteristics were
#'   evaluated. Within a subtrial, doses are escalated and patients backfilled
#'   as in the BF-BOIN-ET design, see \code{\link{sim_bf_boin_et}}.
#'
#' @inheritParams sim_boin_mc
#'
#' @param n_pts,n_tox,n_resp
#'   Integer matrices with one row per level of drug A and one column per level
#'   of drug B, the first of which is drug A alone: the patients treated so
#'   far, the DLTs and the responses, once all patients of the finished
#'   subtrials have been assessed. Matrices of zeros give the first subtrial.
#'
#' @return
#'   An object of class \code{boin_mc_next_subtrial}, which is a list with
#'   components
#'   \item{status}{\code{"next"} when there is another subtrial, otherwise
#'     \code{"stop"}.}
#'   \item{subtrial}{Data frame with the levels \code{dose_a} and \code{dose_b}
#'     (0 for drug A alone) of the combinations of the next subtrial in the
#'     order of escalation. The subtrial starts at the first. No row when there
#'     is none.}
#'   \item{step}{The step of the design the subtrial belongs to: \code{"1"},
#'     \code{"2"}, \code{"3"} (higher levels of drug A) or \code{"3'"} (lower
#'     levels), or \code{NA}.}
#'   \item{stop_reason}{\code{NA}, or why no subtrial follows:
#'     \code{"no_monotherapy_obd"}, \code{"combinations_excluded"} or
#'     \code{"completed"}, see \code{\link{sim_boin_mc}}.}
#'   \item{mono_mtd, mono_obd}{The MTD and the OBD of drug A alone, \code{NA}
#'     when not found.}
#'   \item{start}{The level of drug A at which the combination starts.}
#'   \item{lambda1}{The boundary of the DLT rate behind the third step.}
#'   \item{n_pts, n_tox, n_resp}{The data.}
#'
#' @details
#'   A subtrial counts as finished when its first combination has patients. The
#'   next one is the first of the sequence in \code{\link{sim_boin_mc}} whose
#'   first combination has none. A subtrial is taken to have excluded all its
#'   combinations when its final data do so with \code{n_elimination} patients
#'   or more; in a simulated trial this is decided during the subtrial, when
#'   some outcomes may be unknown.
#'
#' @references
#'   Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design for
#'   monotherapy and combination therapy. Statistical Methods in Medical
#'   Research, 35(12), 2597-2614. \doi{10.1177/09622802261488216}
#'
#' @examples
#' # Drug A alone has been studied at four levels. The MTD is A4 and the OBD is
#' # A3, so the combination starts at A3
#' n_pts <- cbind(B0 = c(3, 6, 12, 9), B1 = 0, B2 = 0)
#' n_tox <- cbind(B0 = c(0, 0, 1, 3), B1 = 0, B2 = 0)
#' n_resp <- cbind(B0 = c(0, 1, 6, 4), B1 = 0, B2 = 0)
#' nxt <- boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
#'                              target_resp = 0.25)
#' nxt
#' nxt$subtrial
#'
#' # After this subtrial, A4 is tried with B1
#' n_pts[3:4, 2:3] <- c(6, 0, 12, 3)
#' n_tox[3:4, 2:3] <- c(1, 0, 3, 2)
#' n_resp[3:4, 2:3] <- c(3, 0, 7, 2)
#' boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
#'                       target_resp = 0.25)
#'
#' @seealso \code{\link{plot.boin_mc_next_subtrial}},
#'   \code{\link{boin_mc_select_obd}}, \code{\link{sim_boin_mc}}
#'
#' @export
boin_mc_next_subtrial <- function(n_pts, n_tox, n_resp, target, target_resp,
                                  target_resp_comb = target_resp,
                                  comb_start = c("obd", "lowest"),
                                  n_elimination = 6, p_saf = NULL,
                                  cutoff_eli = 0.95, cutoff_eli_resp = 0.95,
                                  psi00 = 40, psi11 = 60,
                                  psi_resp_no_dlt = 100,
                                  psi_dlt_no_resp = 0) {

  comb_start <- match.arg(comb_start)
  counts <- boin_mc_check_counts(n_pts, n_tox, n_resp)
  if (dim(counts$n_pts)[1L] != 1L) {
    stop("'n_pts', 'n_tox' and 'n_resp' must be matrices, the data of one ",
         "trial", call. = FALSE)
  }
  size <- dim(counts$n_pts)[-1L]
  labels <- boin_mc_labels(size[1L], size[2L])
  counts <- lapply(counts, function(x) {
    matrix(x, size[1L], size[2L], dimnames = labels$dimnames)
  })
  set <- boin_mc_rules(
    target = target, target_resp = target_resp,
    target_resp_comb = target_resp_comb, p_saf = p_saf, p_tox = NULL,
    p_saf_resp = NULL, p_saf_resp_comb = NULL, cutoff_eli = cutoff_eli,
    cutoff_eli_resp = cutoff_eli_resp, n_elimination = n_elimination,
    comb_start = comb_start, psi00 = psi00, psi11 = psi11,
    psi_resp_no_dlt = psi_resp_no_dlt, psi_dlt_no_resp = psi_dlt_no_resp,
    boinmc_compatible = FALSE, max_n = max(counts$n_pts, 1L)
  )
  if (counts$n_pts[1L, 1L] == 0L && sum(counts$n_pts) > 0L) {
    stop("the first subtrial starts at the lowest level of drug A alone, ",
         "which has no patients", call. = FALSE)
  }

  res <- boin_mc_next_cpp(n_pts = counts$n_pts, n_tox = counts$n_tox,
                          n_resp = counts$n_resp, rules = set$rules)

  found <- nrow(res$path) > 0L
  step <- NA_character_
  if (found) {
    step <- if (res$step == 1L) {
      "3"
    } else if (res$step == 2L) {
      "3'"
    } else if (res$start > 0L) {
      "2"
    } else {
      "1"
    }
  }
  or_na <- function(x) if (x == 0L) NA_integer_ else x
  structure(
    c(
      list(
        status = if (found) "next" else "stop",
        subtrial = data.frame(dose_a = res$path[, 1L], dose_b = res$path[, 2L]),
        step = step,
        stop_reason = if (found) {
          NA_character_
        } else {
          labels$stop_reasons[res$stop_code + 1L]
        },
        mono_mtd = or_na(res$mono_mtd),
        mono_obd = or_na(res$mono_obd),
        start = or_na(res$start),
        lambda1 = set$bounds$lambda1
      ),
      counts
    ),
    class = "boin_mc_next_subtrial"
  )
}
