#' Print the Results over Many Scenarios
#'
#' @description
#'   Print the averages of the operating characteristics over the scenarios of
#'   \code{\link{sim_random_scenarios}}, for all scenarios and by the position
#'   of the correct dose.
#'
#' @param x
#'   An object of class \code{random_oc}.
#'
#' @param digits
#'   Integer scalar. Number of decimals. Defaults to 1.
#'
#' @param ...
#'   Further arguments, currently ignored.
#'
#' @return
#'   \code{x}, invisibly.
#'
#' @examples
#' scenarios <- random_tox_scenarios(n_scenarios = 1000, n_doses = 5,
#'                                   target = 0.30)
#' x <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
#'                           n_cohort = 10, cohort_size = 3)
#' print(x, digits = 2)
#'
#' @seealso \code{\link{sim_random_scenarios}}, \code{\link{plot.random_oc}}
#'
#' @export
print.random_oc <- function(x, digits = 1, ...) {
  check_count(digits, "digits", min_value = 0L)
  cols <- c(n_scenarios = "Scenarios", pct_correct = "Correct (%)",
            pct_patients_correct = "Pts at correct (%)",
            pct_overdose_selected = "Overdose sel. (%)",
            pct_patients_overdose = "Pts at overdose (%)",
            pct_no_selection = "No selection (%)",
            total_n_pts = "Patients", duration = "Duration")
  if (all(is.na(x$oc$duration))) cols <- cols[names(cols) != "duration"]
  format_rows <- function(d, dec) {
    out <- vapply(names(cols), function(m) {
      if (m == "n_scenarios") return(format(d[[m]], big.mark = ","))
      ifelse(is.na(d[[m]]), "-", formatC(d[[m]], format = "f", digits = dec))
    }, character(nrow(d)))
    matrix(out, nrow = nrow(d))
  }
  tab <- format_rows(x$oc, digits)
  se <- format_rows(x$se[1L, , drop = FALSE], digits + 1L)
  se[1L, 1L] <- ""
  tab <- rbind(tab[1L, ], se, tab[-1L, , drop = FALSE])
  dimnames(tab) <- list(c("All scenarios", "  standard error",
                          as.character(x$oc$scenario)[-1L]), unname(cols))

  cat(x$design, " over ", format(x$n_scenarios, big.mark = ","),
      if (x$n_scenarios == 1L) " scenario" else " scenarios",
      if (is.na(x$n_trials)) {
        " (exact for each scenario)"
      } else {
        paste0(", ", format(x$n_trials, big.mark = ","),
               if (x$n_trials == 1L) " trial each" else " trials each")
      }, "\n", sep = "")
  cat("Correct: the true ", x$target_type,
      "; overdose: true DLT probability above ",
      format(x$overdose_cutoff, digits = 3), "\n\n", sep = "")
  print(tab, quote = FALSE, right = TRUE)
  invisible(x)
}
