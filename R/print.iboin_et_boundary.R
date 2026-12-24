#' Print the Decision Boundaries of the iBOIN-ET Design
#'
#' @description
#'   Print the prior information of an iBOIN-ET design and, for every dose,
#'   the numbers of DLTs and responses behind its decisions.
#'
#' @param x
#'   An object of class \code{iboin_et_boundary}, from
#'   \code{\link{iboin_et_boundary}}.
#'
#' @param cohort_size
#'   Integer scalar or \code{NULL}. When given, only the numbers of patients
#'   that are multiples of the cohort size are shown. Defaults to \code{NULL},
#'   every number of patients.
#'
#' @param ...
#'   Unused.
#'
#' @return
#'   The object \code{x}, invisibly.
#'
#' @details
#'   The table has three rows for every dose. The design de-escalates when
#'   the number of DLTs reaches the second row. Otherwise it stays when the
#'   number of responses exceeds the third row, and with fewer responses it
#'   escalates when the number of DLTs is at most the first row and chooses
#'   among the neighboring doses when it is above. A de-escalation boundary
#'   printed as \code{NA} means that no number of DLTs leads to
#'   de-escalation.
#'
#' @examples
#' bd <- iboin_et_boundary(
#'   target = 0.30, target_resp = 0.50,
#'   skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
#'   skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72),
#'   prior_ess = 5, max_n = 30, method = "marginal"
#' )
#' print(bd, cohort_size = 3)
#'
#' @seealso \code{\link{iboin_et_boundary}},
#'   \code{\link{plot.iboin_et_boundary}}
#'
#' @export
print.iboin_et_boundary <- function(x, cohort_size = NULL, ...) {

  # Validate before printing anything, so that a rejected argument does not
  # leave a half-written table behind.
  keep <- seq_along(x$n)
  if (!is.null(cohort_size)) {
    check_count(cohort_size, "cohort_size", 1L)
    keep <- keep[x$n %% as.integer(cohort_size) == 0L]
  }

  n_doses <- length(x$skeleton)
  dose_names <- paste0("DL", seq_len(n_doses))

  cat(iboin_et_design_name(x$method), " decision boundaries\n", sep = "")
  cat("  target DLT rate      : ", format(x$target), "\n", sep = "")
  cat("  target response rate : ", format(x$target_resp), "\n", sep = "")
  cat("  p_saf / p_tox        : ", format(x$p_saf), " / ", format(x$p_tox),
      "\n", sep = "")
  cat("  p_saf_resp           : ", format(x$p_saf_resp), "\n", sep = "")
  cat("  prior OBD            : DL", x$prior_obd, "\n", sep = "")
  cat("  robust prior         : ", if (x$robust) "yes" else "no", "\n",
      sep = "")
  cat("\n")

  tox <- apply(x$prior, c(3L, 1L), sum)
  prior_tab <- cbind(
    "Skeleton (DLT)" = x$skeleton,
    "Skeleton (response)" = x$skeleton_resp,
    "Prior ESS" = x$prior_ess,
    "Pr(p_saf)" = round(tox[, "p_saf"], 3),
    "Pr(target)" = round(tox[, "target"], 3),
    "Pr(p_tox)" = round(tox[, "p_tox"], 3),
    "Pr(target_resp)" = round(
      apply(x$prior[, "target_resp", , drop = FALSE], 3L, sum), 3
    )
  )
  rownames(prior_tab) <- dose_names
  cat("Prior information:\n")
  print(prior_tab)
  cat("\n")

  if (length(keep) == 0L) {
    cat("No sample size in the table is a multiple of the cohort size.\n")
    return(invisible(x))
  }

  n_keep <- x$n[keep]
  deesc <- x$b_deesc[, keep, drop = FALSE]
  deesc[deesc > matrix(n_keep, n_doses, length(keep), byrow = TRUE)] <-
    NA_integer_
  tab <- matrix(NA_integer_, 3L * n_doses, length(keep))
  at <- 3L * seq_len(n_doses)
  tab[at - 2L, ] <- x$b_esc[, keep, drop = FALSE]
  tab[at - 1L, ] <- deesc
  tab[at, ] <- x$b_resp[, keep, drop = FALSE]
  rownames(tab) <- as.vector(rbind(
    paste(dose_names, "escalate if # of DLT <="),
    paste(dose_names, "de-escalate if # of DLT >="),
    paste(dose_names, "stay if # of responses >")
  ))
  colnames(tab) <- n_keep
  cat("Number of patients treated at the current dose (columns):\n")
  print(tab, na.print = "NA")

  invisible(x)
}
