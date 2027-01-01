#' Simulate the Trials of Several Scenarios
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. Call the simulation
#'   function of the design once, with the true values of all the scenarios
#'   attached to those of the first one; see \code{scenario_rows()}.
#'
#' @param des Result of \code{random_design()}.
#' @param args List of the arguments of the design.
#' @param input Result of \code{random_truth_rows()}.
#' @param at Integer vector, the scenarios to simulate.
#' @param n_trials Number of trials per scenario.
#' @param seed,paired As in \code{\link{sim_random_scenarios}}.
#'
#' @return
#'   List with the result of \code{oc_trial_cells()} for the consecutive trials
#'   of the scenarios, the matrices \code{n_tox} and \code{n_resp} of the
#'   trials, and \code{set}, with the \code{design}, its \code{target_type}
#'   and \code{type}, and \code{p_true}, the DLT probabilities of the first
#'   scenario.
#'
#' @noRd
random_run <- function(des, args, input, at, n_trials, seed, paired) {
  true_values <- lapply(stats::setNames(nm = names(input$rows)),
                        function(name) {
    rows <- input$rows[[name]][at, , drop = FALSE]
    first <- rows[1L, ]
    dim(first) <- input$dims[[match(name, names(input$rows))]]
    structure(first, scenario_rows = rows)
  })
  x <- do.call(des$fun, c(
    args, true_values,
    list(n_trials = n_trials * length(at), keep_trials = TRUE, seed = seed,
         paired = paired)
  ))
  if (inherits(x, "waterfall_oc")) {
    set <- list(design = "Waterfall", target_type = "MTD",
                type = "combination")
    found <- list(selected = x$trials$mtd,
                  n_pts = matrix(as.numeric(x$trials$n_pts), nrow = x$n_trials),
                  duration = NULL)
  } else {
    set <- oc_extract(x)[c("design", "target_type", "type")]
    found <- oc_trial_cells(x, set$design)
  }
  set$p_true <- as.numeric(x$p_true)
  counts <- lapply(x$trials[intersect(c("n_tox", "n_resp"), names(x$trials))],
                   function(n) matrix(as.numeric(n), nrow = x$n_trials))
  c(found, counts, list(set = set))
}
