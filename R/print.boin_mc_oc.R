#' Print the Operating Characteristics of the BOIN-MC Design
#'
#' @param x An object of class \code{boin_mc_oc} from
#'   \code{\link{sim_boin_mc}}.
#'
#' @param digits Integer scalar. Decimal places. Defaults to 1.
#'
#' @param percent Logical scalar. Show the patients, DLTs and responses at
#'   each combination as percentages of their totals. Defaults to
#'   \code{FALSE}.
#'
#' @param kable Logical scalar. Print the table with \code{knitr::kable()}.
#'   Defaults to \code{FALSE}.
#'
#' @param kable_format Character scalar. Format passed to
#'   \code{knitr::kable()}. Defaults to \code{"pipe"}.
#'
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' p_true <- cbind(c(0.05, 0.15, 0.30), c(0.10, 0.30, 0.45),
#'                 c(0.20, 0.45, 0.60))
#' p_resp <- cbind(c(0.10, 0.25, 0.35), c(0.25, 0.50, 0.55),
#'                 c(0.40, 0.60, 0.65))
#' oc <- sim_boin_mc(target = 0.30, target_resp = 0.25, p_true = p_true,
#'                   p_resp = p_resp, n_cohort = 10, cohort_size = 3,
#'                   window = 1, resp_window = 2, accrual_rate = 3,
#'                   n_trials = 100, seed = 1)
#' print(oc)
#' print(oc, percent = TRUE)
#'
#' @seealso \code{\link{sim_boin_mc}}
#'
#' @export
print.boin_mc_oc <- function(x, digits = 1, percent = FALSE, kable = FALSE,
                             kable_format = "pipe", ...) {

  check_flag(percent, "percent")
  tab <- comb_boin12_oc_table(x, digits, percent = percent)

  if (kable) {
    if (!requireNamespace("knitr", quietly = TRUE)) {
      stop("Package 'knitr' is needed when 'kable' is TRUE", call. = FALSE)
    }
    print(knitr::kable(tab, format = kable_format, row.names = FALSE))
    return(invisible(x))
  }

  boin_mc_header(x, paste(x$design, "operating characteristics"))
  print(tab, row.names = FALSE, right = TRUE)

  line <- function(text, value, unit = "", places = digits) {
    cat(formatC(text, width = -37), ": ", format(round(value, places)), unit,
        "\n", sep = "")
  }
  cat("\n")
  line("No OBD selected", x$percent_no_obd, "%")
  line("Trials with a combination", 100 -
         x$stop_reason_percent[["no_monotherapy_obd"]], "%")
  line("Average number of patients", x$total_n_pts)
  line("  of which backfilled", x$total_n_bf)
  line("Average number of subtrials", x$mean_subtrials, places = 2)
  line("Average duration", x$duration)
  line("  with drug A alone", x$duration_mono)

  name <- function(z) paste0("A", z[, "dose_a"], "B", z[, "dose_b"],
                             collapse = ", ")
  if (nrow(x$true_obd) == 0L) {
    cat("\nTrue OBD                             : none\n")
  } else {
    cat("\nTrue OBD (highest true utility)      : ", name(x$true_obd), "\n",
        sep = "")
    line("  Selected as the OBD", x$pct_true_obd_selected, "%")
    line("  Patients treated there", x$pct_patients_true_obd, "%")
  }
  cat("Combinations above the target DLT    : ",
      nrow(x$overdose$combinations), " of ", x$n_rows * x$n_cols, "\n",
      sep = "")
  line("  Selected as the OBD", x$overdose$pct_selected, "%")
  line("  Patients treated there", x$overdose$pct_patients, "%")

  invisible(x)
}
