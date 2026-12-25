#' Next Dose Combination in a BOIN-ETC Trial
#'
#' @description
#'   Decide the dose combination of the next cohort of a trial run with the
#'   BOIN-ETC design of Kakizume et al. (2024) from the numbers of patients,
#'   DLTs and responses at every combination: the next combination of the
#'   current subtrial or the first one of the next subtrial. The rules are
#'   those of \code{\link{sim_boin_etc}}, so the decisions taken during the
#'   trial are the ones whose operating characteristics it reports.
#'
#' @inheritParams boin_etc_simulate
#' @inheritParams comb_boin12_next
#'
#' @param n_pts,n_tox,n_resp
#'   Integer matrices with one row per dose level of drug A and one column per
#'   dose level of drug B. Numbers of patients treated, of patients with a DLT
#'   and of patients with a response at every combination.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. The decision is
#'   \code{"new subtrial"} when the current subtrial has ended and another one
#'   starts. When combinations tie, \code{next_dose} holds all of them. The
#'   additional component \code{candidate} holds the candidate of the subtrial
#'   that has ended, \code{NULL} when it goes on or has none.
#'
#' @details
#'   Within a subtrial the decision is that of
#'   \code{\link{boin_et_decision_table}}. When it does not settle the dose,
#'   the design goes to the next higher combination of the subtrial if it has
#'   not been tried, and otherwise to the one with the highest response rate
#'   among the current combination and its neighbors in the subtrial, a tie
#'   being broken at random. A subtrial ends when the next combination already
#'   has \code{n_earlystop} patients. The maximum number of cohorts is not
#'   checked.
#'
#'   The function finds the current subtrial from \code{current}: the first
#'   column and the last row belong to the first subtrial, and every other
#'   combination to one of the later ones, given by \code{subtrials}.
#'
#' @references
#'   Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
#'   Bayesian optimal interval design considering efficacy and toxicity to
#'   identify the optimal dose combinations. Statistical Methods in Medical
#'   Research, 33(4), 716-727. \doi{10.1177/09622802241236936}
#'
#' @examples
#' # Three levels of drug A and three of drug B; the last cohort was treated
#' # at A2B1
#' n_pts  <- rbind(c(3, 0, 0), c(3, 0, 0), 0)
#' n_tox  <- rbind(c(0, 0, 0), c(1, 0, 0), 0)
#' n_resp <- rbind(c(0, 0, 0), c(2, 0, 0), 0)
#' boin_etc_next(target = 0.30, target_resp = 0.60, n_pts = n_pts,
#'               n_tox = n_tox, n_resp = n_resp, current = c(2, 1))
#'
#' # With six patients there the subtrial ends and the next one starts
#' n_pts[2, 1] <- 6
#' n_resp[2, 1] <- 4
#' x <- boin_etc_next(target = 0.30, target_resp = 0.60, n_pts = n_pts,
#'                    n_tox = n_tox, n_resp = n_resp, current = c(2, 1))
#' x
#' x$candidate
#'
#' @seealso \code{\link{sim_boin_etc}}, \code{\link{boin_etc_select_obd}},
#'   \code{\link{plot.dose_next}}
#' @export
boin_etc_next <- function(target, target_resp, n_pts, n_tox, n_resp, current,
                          subtrials = c("etc1", "etc2", "etc3"),
                          n_earlystop = 6,
                          etc1_start = c("diagonal", "below"),
                          rule4 = c("paper", "authors_code"),
                          p_saf = NULL, p_tox = NULL, p_saf_resp = NULL,
                          prior = rep(1 / 6, 6), cutoff_eli = 0.95,
                          p_eli = NULL) {

  subtrials <- match.arg(subtrials)
  etc1_start <- match.arg(etc1_start)
  rule4 <- match.arg(rule4)
  counts <- next_dose_count_matrix(list(n_pts = n_pts, n_tox = n_tox,
                                        n_resp = n_resp))
  dims <- dim(counts$n_pts)
  if (any(dims < 2L)) {
    stop("'n_pts' must have at least two levels of each drug", call. = FALSE)
  }
  cell <- check_current_dose(current, counts$n_pts)
  check_count(n_earlystop, "n_earlystop", 1L)
  check_scalar_prob(cutoff_eli, "cutoff_eli")
  bd <- boin_et_boundary(target, target_resp, p_saf = p_saf, p_tox = p_tox,
                         p_saf_resp = p_saf_resp, prior = prior)
  if (is.null(p_eli)) p_eli <- target
  check_scalar_prob(p_eli, "p_eli")
  max_n <- max(counts$n_pts)

  res <- boin_etc_next_cpp(
    list(subtrials = match(subtrials, c("etc1", "etc2", "etc3")) - 1L,
         start_rule = if (etc1_start == "below") 1L else 0L,
         rule4 = if (rule4 == "authors_code") 1L else 0L,
         n_earlystop = as.integer(n_earlystop), max_n = max_n,
         dec = as.integer(boin_et_decision_codes(bd$lambda1, bd$lambda2,
                                                 bd$eta1, max_n)),
         tox_ok = boin_etc_tox_table(p_eli, cutoff_eli, max_n)),
    as.vector(counts$n_pts), as.vector(counts$n_tox),
    as.vector(counts$n_resp), dims[1L], dims[2L], cell - 1L
  )

  label <- function(k) dose_next_label(k, dims)
  n <- counts$n_pts[cell]
  pt <- counts$n_tox[cell] / n
  pe <- counts$n_resp[cell] / n
  category <- if (pt <= bd$lambda1) 1L else if (pt >= bd$lambda2) -1L else 0L
  reason <- paste0(
    next_dose_interval_rule(pt, category, bd$lambda1, bd$lambda2,
                            c("lambda1", "lambda2"), label(cell),
                            open_upper = FALSE),
    ", and the response rate is ", dose_next_number(pe), ", ",
    if (pe <= bd$eta1) "at most" else "above", " eta1 = ",
    dose_next_number(bd$eta1), ": the rule calls for ",
    c("an escalation", "a stay", "a de-escalation",
      paste("the next higher combination, if it has not been tried, or for",
            "the one with the highest response rate among the current",
            "combination and its neighbors"))[res$code + 1L],
    " along the current subtrial."
  )
  # A random tie can end the subtrial for one of the doses only.
  ended <- unique(res$subtrial_ended)
  local <- unique(res$local)
  note <- NA_character_
  if (any(ended)) {
    last <- unique(res$local[res$subtrial_ended])
    note <- if (all(last > 0L)) {
      paste0("The current subtrial ends",
             if (length(ended) > 1L) " if the random choice falls on" else
               " with the candidate",
             " ", paste(label(last), collapse = " or "),
             ", which has at least 'n_earlystop' = ", n_earlystop,
             " patients.")
    } else {
      paste("The lowest combination of the current subtrial is excluded, so",
            "that it ends without a candidate.")
    }
  } else if (res$code %in% c(0L, 2L) && all(local == cell)) {
    note <- if (res$code == 0L) {
      "The next combination of the subtrial is excluded or does not exist."
    } else {
      "The current combination is the lowest of the subtrial."
    }
  }
  go <- res$`next`[res$`next` > 0L]
  stop_code <- res$stop_code[res$stop_code >= 0L]
  tried <- counts$n_pts > 0L
  rate <- function(x) {
    as.vector(ifelse(tried, x / counts$n_pts, NA_real_))
  }
  out <- dose_next_object(
    design = "BOIN-ETC",
    rules = c(
      "target DLT rate" = format(bd$target),
      "target response rate" = format(bd$target_resp),
      "DLT rate" = paste0("low at most ", dose_next_number(bd$lambda1),
                          ", high at least ", dose_next_number(bd$lambda2)),
      "response rate" = paste("above", dose_next_number(bd$eta1),
                              "for a stay")
    ),
    current = cell,
    next_dose = go,
    doses = data.frame(
      n_pts = as.vector(counts$n_pts), n_tox = as.vector(counts$n_tox),
      n_resp = as.vector(counts$n_resp), tox_rate = rate(counts$n_tox),
      resp_rate = rate(counts$n_resp), excluded = res$excluded
    ),
    reason = reason,
    note = note,
    stop_reason = if (length(go) == 0L) {
      boin_etc_stop_reasons()[stop_code[1L] + 1L]
    } else {
      NA_character_
    },
    new_subtrial = all(ended),
    dims = dims,
    settings = list(target = bd$target, target_resp = bd$target_resp,
                    subtrials = subtrials, n_earlystop = n_earlystop,
                    etc1_start = etc1_start, rule4 = rule4, p_saf = bd$p_saf,
                    p_tox = bd$p_tox, p_saf_resp = bd$p_saf_resp,
                    prior = prior, cutoff_eli = cutoff_eli, p_eli = p_eli,
                    lambda1 = bd$lambda1, lambda2 = bd$lambda2,
                    eta1 = bd$eta1)
  )
  if (all(ended) && length(local) == 1L && local > 0L) {
    out$candidate <- c(dose_a = (local - 1L) %% dims[1L] + 1L,
                       dose_b = (local - 1L) %/% dims[1L] + 1L)
  }
  out
}
