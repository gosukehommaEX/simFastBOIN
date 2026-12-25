#' Print the Operating Characteristics of BARD
#'
#' @description
#'   Print the true rates, the percentages of trials that select each dose as
#'   the MTD and as the optimal biological dose, the average numbers of
#'   patients, the average duration and the balance of the two doses.
#'
#' @param x
#'   An object of class \code{bard_oc} from \code{\link{sim_bard}}.
#'
#' @param digits
#'   Integer scalar. Number of decimal places. Defaults to 1.
#'
#' @param percent
#'   Logical scalar. Show the average numbers of patients as percentages of
#'   the total. Defaults to \code{FALSE}.
#'
#' @param kable
#'   Logical scalar. Print the table through \code{knitr::kable()}.
#'   Defaults to \code{FALSE}.
#'
#' @param kable_format
#'   Character scalar passed to \code{knitr::kable()} as \code{format}.
#'   Defaults to \code{"pipe"}.
#'
#' @param ...
#'   Further arguments, ignored.
#'
#' @return
#'   \code{x}, invisibly.
#'
#' @details
#'   The last column holds the total over the doses, and in the selection rows
#'   the percentage of trials that select no dose. The factors that enter the
#'   minimization are marked with an asterisk.
#'
#' @examples
#' oc <- sim_bard(
#'   target = 0.25, p_true = c(0.04, 0.12, 0.25),
#'   p_resp = c(0.15, 0.35, 0.35), n_cohort = 6, cohort_size = 3, window = 1,
#'   accrual_rate = 3, n_earlystop = 9, n_trials = 200, seed = 1
#' )
#' print(oc, digits = 2)
#'
#' @seealso \code{\link{sim_bard}}
#' @export
print.bard_oc <- function(x, digits = 1, percent = FALSE, kable = FALSE,
                          kable_format = "pipe", ...) {

  if (!is.logical(percent) || length(percent) != 1L || is.na(percent)) {
    stop("'percent' must be TRUE or FALSE", call. = FALSE)
  }

  tab <- bard_table(x, percent)
  rownames(tab) <- tab$Item
  tab <- as.matrix(tab[, -1L, drop = FALSE])
  tab <- round(tab, digits)

  if (kable) {
    if (!requireNamespace("knitr", quietly = TRUE)) {
      stop("Package 'knitr' is needed when 'kable' is TRUE", call. = FALSE)
    }
    print(knitr::kable(tab, format = kable_format, row.names = TRUE))
    return(invisible(x))
  }

  bard_header(x)
  cat("\n")

  print(tab, na.print = "")

  num <- function(value) format(round(value, digits))
  cat("\nTrials that compare two doses         : ", num(x$percent_two_doses),
      "%\n", sep = "")
  cat("Average duration (Stage 1 + Stage 2)  : ", num(x$duration), " (",
      num(x$duration_stage1), " + ", num(x$duration_stage2), ")\n", sep = "")
  if (x$percent_two_doses > 0) {
    known <- ifelse(x$settings$covariate_balanced, "*", "")
    cat("Imbalance of the factors (% points)   : ",
        paste0(names(x$imbalance), known, " ",
               vapply(x$imbalance, num, character(1)), collapse = ", "),
        "\n", sep = "")
    cat("Difference in the numbers of patients : ",
        num(x$imbalance_allocation), "\n", sep = "")
  }

  invisible(x)
}
