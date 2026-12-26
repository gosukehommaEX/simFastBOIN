#' Print the Dose for the Next Cohort of a Trial
#'
#' @description
#'   Display the decision returned by the functions that give the dose of the
#'   next cohort from the data of a running trial: the rules, the decision and
#'   its reason, the dose for a backfill patient where the design has one, and
#'   the data of every dose.
#'
#' @param x
#'   An object of class \code{dose_next}, returned by
#'   \code{\link{bf_boin_next}}, \code{\link{be_boin_next}},
#'   \code{\link{bf_boin_et_next}}, \code{\link{mab_boin_next}},
#'   \code{\link{two_stage_bf_boin_et_next}},
#'   \code{\link{tite_boin_et_next}}, \code{\link{gboin_et_next}},
#'   \code{\link{tite_gboin_et_next}}, \code{\link{tite_boin12_next}},
#'   \code{\link{pkboin12_next}}, \code{\link{tite_pkboin12_next}},
#'   \code{\link{comb_boin12_next}}, \code{\link{tite_comb_boin12_next}},
#'   \code{\link{waterfall_next}} or \code{\link{boin_etc_next}}.
#'
#' @param digits
#'   Integer scalar. Number of decimals of the estimates. Defaults to 3.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @examples
#' patients <- data.frame(
#'   dose      = c(1, 1, 1, 2, 2, 2),
#'   cohort    = c(1, 1, 1, 2, 2, 2),
#'   enter     = c(0, 10, 20, 50, 60, 70),
#'   tox_time  = c(NA, NA, NA, NA, 75, NA),
#'   resp_time = c(NA, 30, NA, 65, 80, NA)
#' )
#' x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
#'                      patients = patients, time = 101, n_doses = 5,
#'                      window = 30)
#' print(x)
#'
#' @export
print.dose_next <- function(x, digits = 3, ...) {

  wrap <- function(text, prefix = "  ") {
    cat(strwrap(text, width = 78, initial = prefix, prefix = prefix),
        sep = "\n")
  }
  cat(x$design, " design: dose for the next cohort\n", sep = "")
  rules <- x$rules
  if (!is.null(x$settings$time)) {
    rules <- c(rules, time = format(x$settings$time))
  }
  cat(paste0("  ", format(names(rules)), " : ", rules, "\n"), sep = "")

  cat("\nDecision: ", dose_next_sentence(x), "\n", sep = "")
  wrap(x$reason)
  if (x$tie) {
    wrap("The doses tie, and the design chooses one of them at random.")
  }
  for (text in x$note) wrap(text)
  if (!is.null(x$backfill)) {
    cat("\nBackfill: ", if (is.na(x$backfill$dose)) {
      "no dose is open"
    } else {
      paste0("a patient who arrives now is treated at ",
             dose_next_label(x$backfill$dose, x$dims))
    }, "\n", sep = "")
    wrap(x$backfill$reason)
  }

  labels <- c(
    dose = "Dose", n_pts = "Patients", n_pending = "Pending", n_tox = "DLTs",
    n_resp = "Resp.", tox_score = "Tox. score", resp_score = "Eff. score",
    tox_rate = "DLT rate", resp_rate = "Resp. rate", tox_mean = "Mean tox.",
    resp_mean = "Mean eff.", pk_mean = "PK mean",
    prob_low = "Pr(low PK)", desirability = "Desirability", value = "Value",
    status = "Status"
  )
  doses <- x$doses
  if (!is.null(x$dims)) {
    doses$dose <- dose_next_label(seq_len(nrow(doses)), x$dims)
    doses <- doses[doses$status != "not treated", ]
  }
  shown <- doses[intersect(names(labels), names(doses))]
  for (nm in intersect(c("tox_rate", "resp_rate", "tox_mean", "resp_mean",
                         "prob_low", "desirability", "value"),
                       names(shown))) {
    shown[[nm]] <- dose_next_number(shown[[nm]], digits)
  }
  if ("pk_mean" %in% names(shown)) {
    text <- format(signif(shown$pk_mean, digits + 1), trim = TRUE)
    shown$pk_mean <- ifelse(is.na(shown$pk_mean), "-", text)
  }
  names(shown) <- labels[names(shown)]
  cat("\n")
  # The designs with PK values have more columns than a line of 80 holds.
  old <- options(width = max(getOption("width"), 100L))
  on.exit(options(old))
  print(shown, row.names = FALSE, right = TRUE)
  invisible(x)
}
