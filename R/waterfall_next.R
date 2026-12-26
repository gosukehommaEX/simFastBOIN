#' Next Dose Combination in a Waterfall Trial
#'
#' @description
#'   Decide the dose combination of the next cohort of a trial run with the
#'   waterfall design of Zhang and Yuan (2016) from the numbers of patients and
#'   DLTs at every combination: the next combination of the current subtrial or
#'   the first one of the next subtrial. The rules are those of
#'   \code{\link{sim_waterfall}}, so the decisions taken during the trial are
#'   the ones whose operating characteristics it reports.
#'
#' @inheritParams waterfall_simulate
#' @inheritParams comb_boin12_next
#'
#' @param n_pts,n_tox
#'   Integer matrices with one row per dose level of drug A, the drug with
#'   fewer levels, and one column per dose level of drug B. Numbers of patients
#'   treated and of patients with a DLT at every combination.
#'
#' @return
#'   An object of class \code{dose_next}, as returned by
#'   \code{\link{bf_boin_et_next}}, without a backfill dose. The decision is
#'   \code{"new subtrial"} when the current subtrial has ended and another one
#'   starts. The additional component \code{candidate} holds the candidate MTD
#'   of the subtrial that has ended, \code{NULL} when it goes on or has none.
#'
#' @details
#'   Within a subtrial the decision is that of
#'   \code{\link{boin_decision_table}}. A subtrial ends when the next
#'   combination already has \code{n_earlystop} patients or when its maximum
#'   number of cohorts is enrolled. The first rule is that of the 'BOIN'
#'   package; in the article a subtrial ends when the current combination has
#'   that many patients, whatever the decision. The next subtrial runs along
#'   the row below that of the candidate MTD of the one that has ended, starting
#'   one column to the right of the candidate.
#'
#'   The function finds the current subtrial from \code{current}: the first
#'   column and the last row belong to the first subtrial, and the rest of
#'   every other row is a subtrial of its own. With the option
#'   \code{titration} of \code{\link{sim_waterfall}} the first subtrial begins
#'   with one patient per dose, up to the first DLT; use the function from the
#'   first full cohort on.
#'
#' @references
#'   Zhang, L. and Yuan, Y. (2016). A Practical Bayesian Design to Identify the
#'   Maximum Tolerated Dose Contour for Drug Combination Trials. Statistics in
#'   Medicine, 35(27), 4924-4936.
#'
#' @examples
#' # Three levels of drug A and four of drug B. The first subtrial has reached
#' # A3B2, where three of six patients had a DLT
#' n_pts <- rbind(c(3, 0, 0, 0), c(3, 0, 0, 0), c(9, 6, 0, 0))
#' n_tox <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 0), c(2, 3, 0, 0))
#' waterfall_next(target = 0.30, n_pts = n_pts, n_tox = n_tox,
#'                current = c(3, 2), cohort_size = 3)
#'
#' # With twelve patients at A3B1 the subtrial ends and the next one starts
#' n_pts[3, 1] <- 12
#' n_tox[3, 1] <- 3
#' x <- waterfall_next(target = 0.30, n_pts = n_pts, n_tox = n_tox,
#'                     current = c(3, 2), cohort_size = 3)
#' x
#' x$candidate
#'
#' @seealso \code{\link{sim_waterfall}}, \code{\link{waterfall_select_mtd}},
#'   \code{\link{plot.dose_next}}
#' @export
waterfall_next <- function(target, n_pts, n_tox, current, cohort_size,
                           n_cohort = NULL, n_earlystop = 12, p_saf = NULL,
                           p_tox = NULL, cutoff_eli = 0.95, extrasafe = FALSE,
                           offset = 0.05, bound_mtd = FALSE) {

  counts <- next_dose_count_matrix(list(n_pts = n_pts, n_tox = n_tox))
  dims <- dim(counts$n_pts)
  if (dims[1L] < 2L || dims[1L] > dims[2L]) {
    stop("'n_pts' must have at least two rows and no more rows than columns; ",
         "the drug with fewer levels is drug A", call. = FALSE)
  }
  cell <- check_current_dose(current, counts$n_pts)
  check_count(cohort_size, "cohort_size", 1L)
  check_count(n_earlystop, "n_earlystop", 1L)
  check_flag(bound_mtd, "bound_mtd")
  n_cohort <- waterfall_n_cohort(n_cohort, cohort_size, dims)
  bound <- boin_boundary(target, max(counts$n_pts), p_saf = p_saf,
                         p_tox = p_tox, cutoff_eli = cutoff_eli,
                         extrasafe = extrasafe, offset = offset)
  b_elim <- bound$b_elim
  b_elim[is.na(b_elim)] <- 0L

  res <- waterfall_next_cpp(
    list(n_cohort = n_cohort, cohort_size = as.integer(cohort_size),
         n_earlystop = as.integer(n_earlystop), extrasafe = extrasafe,
         bound_mtd = bound_mtd, target = as.numeric(target),
         cutoff_eli = as.numeric(cutoff_eli), offset = as.numeric(offset),
         lambda_d = bound$lambda_d, b_esc = bound$b_esc,
         b_deesc = bound$b_deesc, b_elim = as.integer(b_elim)),
    as.vector(counts$n_pts), as.vector(counts$n_tox), dims[1L], dims[2L],
    cell - 1L
  )

  label <- function(k) dose_next_label(k, dims)
  n <- counts$n_pts[cell]
  y <- counts$n_tox[cell]
  category <- if (y <= bound$b_esc[n]) {
    1L
  } else if (y >= bound$b_deesc[n]) {
    -1L
  } else {
    0L
  }
  reason <- paste0(
    next_dose_interval_rule(y / n, category, bound$lambda_e, bound$lambda_d,
                            c("lambda_e", "lambda_d"), label(cell)),
    ": the rule calls for ",
    c("a de-escalation", "a stay", "an escalation")[category + 2L],
    " along the current subtrial."
  )
  note <- NA_character_
  if (res$subtrial_ended) {
    note <- if (res$candidate > 0L) {
      paste0("The current subtrial ends with the candidate MTD ",
             label(res$candidate), ".",
             if (res$row_after_first) {
               paste(" Its data would lead to an escalation, so that the",
                     "rest of its row is explored next.")
             })
    } else {
      "The current subtrial ends without a candidate MTD."
    }
  } else if (category != 0L && res$`next` == cell) {
    note <- if (category > 0L) {
      "The next combination of the subtrial is eliminated or does not exist."
    } else {
      "The current combination is the lowest of the subtrial."
    }
  }
  out <- dose_next_object(
    design = "Waterfall",
    rules = c(
      "target DLT rate" = format(target),
      "DLT rate" = paste0("escalate at most ",
                          dose_next_number(bound$lambda_e),
                          ", de-escalate above ",
                          dose_next_number(bound$lambda_d))
    ),
    current = cell,
    next_dose = if (res$`next` > 0L) res$`next` else integer(0),
    doses = data.frame(
      n_pts = as.vector(counts$n_pts),
      n_tox = as.vector(counts$n_tox),
      tox_rate = ifelse(counts$n_pts > 0L, counts$n_tox / counts$n_pts,
                        NA_real_)[seq_len(prod(dims))],
      excluded = res$eliminated
    ),
    reason = reason,
    note = note,
    stop_reason = if (res$stop_code >= 0L) {
      c("completed", "first_subtrial_no_mtd", "later_subtrial_no_mtd",
        "max_sample_size")[res$stop_code + 1L]
    } else {
      NA_character_
    },
    new_subtrial = res$subtrial_ended,
    dims = dims,
    settings = list(target = target, cohort_size = cohort_size,
                    n_cohort = n_cohort, n_earlystop = n_earlystop,
                    p_saf = bound$p_saf, p_tox = bound$p_tox,
                    cutoff_eli = cutoff_eli, extrasafe = extrasafe,
                    offset = offset, bound_mtd = bound_mtd,
                    lambda_e = bound$lambda_e, lambda_d = bound$lambda_d)
  )
  if (res$candidate > 0L) {
    out$candidate <- c(dose_a = (res$candidate - 1L) %% dims[1L] + 1L,
                       dose_b = (res$candidate - 1L) %/% dims[1L] + 1L)
  }
  out
}
