#' Correct Doses and Overdoses of All Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}.
#'
#' @param scenarios,truth,overdose_cutoff As in
#'   \code{\link{sim_random_scenarios}}.
#' @param input Result of \code{random_truth_rows()}.
#' @param set List with the \code{design} (its name), its \code{target_type}
#'   and \code{type}, as in the result of \code{oc_extract()}.
#'
#' @return
#'   List with the logical matrices \code{correct} and \code{over} and the
#'   matrix \code{p_true}, one row per scenario and one column per dose, and
#'   \code{overdose_cutoff}.
#'
#' @noRd
random_truth_cells <- function(scenarios, truth, overdose_cutoff, input,
                               set) {
  n_scenarios <- length(input$names)
  if (inherits(scenarios, "random_scenarios")) {
    if (!is.null(truth)) {
      stop("'truth' is for scenarios given as a list", call. = FALSE)
    }
    at <- if (set$target_type == "MTD") scenarios$mtd else scenarios$obd
    p_true <- input$p_true
    correct <- matrix(FALSE, n_scenarios, ncol(p_true))
    correct[cbind(seq_len(n_scenarios), at)] <- TRUE
    if (is.null(overdose_cutoff)) {
      overdose_cutoff <- scenarios$settings$tox_limit
      if (is.null(overdose_cutoff)) overdose_cutoff <- scenarios$target
    }
  } else {
    if (!inherits(truth, "oc_scenarios") || is.null(attr(truth, "type"))) {
      stop("scenarios given as a list need 'truth', the result of ",
           "oc_scenarios()", call. = FALSE)
    }
    if (!identical(levels(truth$scenario), input$names)) {
      stop("'truth' must hold the scenarios of 'scenarios' with the same ",
           "names and in the same order", call. = FALSE)
    }
    if (attr(truth, "type") != set$type) {
      stop("the design and 'truth' must be both for a single agent or both ",
           "for a drug combination", call. = FALSE)
    }
    if (set$target_type == "OBD" && !"true_obd" %in% names(truth)) {
      stop("design '", set$design, "' selects an OBD, so 'truth' needs ",
           "response probabilities", call. = FALSE)
    }
    by_row <- function(x) matrix(x, nrow = n_scenarios, byrow = TRUE)
    p_true <- by_row(truth$p_true)
    correct <- by_row(if (set$target_type == "MTD") truth$true_mtd else
      truth$true_obd)
    differ <- function(a, b) {
      !is.null(a) && !is.null(b) &&
        (!identical(dim(a), dim(b)) || any(abs(a - b) > 1e-10))
    }
    if (differ(p_true, input$p_true)) {
      stop("the DLT probabilities differ between 'scenarios' and 'truth'",
           call. = FALSE)
    }
    p_resp <- if (!is.null(truth$p_resp)) by_row(truth$p_resp)
    if (differ(p_resp, input$p_resp)) {
      stop("the response probabilities differ between 'scenarios' and ",
           "'truth'", call. = FALSE)
    }
    if (is.null(overdose_cutoff)) overdose_cutoff <- attr(truth, "tox_limit")
  }
  check_scalar_prob(overdose_cutoff, "overdose_cutoff")
  list(correct = correct, over = p_true - overdose_cutoff > 1e-12,
       p_true = p_true, overdose_cutoff = overdose_cutoff)
}
