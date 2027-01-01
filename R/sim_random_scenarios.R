#' Simulate a Design over Many Scenarios at Once
#'
#' @description
#'   Simulate one of the designs of the package over many scenarios, usually
#'   generated at random by \code{\link{random_tox_scenarios}} or
#'   \code{\link{random_tox_resp_scenarios}}, and average the operating
#'   characteristics over them. All scenarios are simulated in one call of the
#'   C++ engine, so that ten thousand scenarios with one trial each take little
#'   longer than one scenario with ten thousand trials.
#'
#' @param design
#'   The simulation function of the design, for example \code{sim_boin} or
#'   \code{sim_bf_boin_et}, or its name. Every function that simulates one
#'   scenario can be used, and \code{oc_3p3} for the 3+3 design.
#'
#' @param scenarios
#'   The scenarios: the result of \code{\link{random_tox_scenarios}} or
#'   \code{\link{random_tox_resp_scenarios}}, or a list with one element per
#'   scenario. Such an element is a list with the true values that the
#'   simulation function takes, for example \code{p_true} and \code{p_resp},
#'   \code{p_grade} and \code{p_resp_grade}, or \code{pk_true}; all scenarios
#'   have the same number of doses.
#'
#' @param n_trials
#'   Integer scalar. Number of trials per scenario. Defaults to 1, which gives
#'   the most precise averages for a given total number of trials; see the
#'   details.
#'
#' @param ...
#'   The other arguments of the simulation function, with their full names, for
#'   example \code{target}, \code{n_cohort} and \code{cohort_size}.
#'
#' @param truth
#'   The result of \code{\link{oc_scenarios}} for the same scenarios with the
#'   same names. It is needed when \code{scenarios} is a list, to know the
#'   correct doses, except for \code{\link{sim_waterfall}}, whose true doses
#'   follow from \code{target}.
#'
#' @param overdose_cutoff
#'   Numeric scalar or \code{NULL}. A dose whose true DLT probability is above
#'   this value is an overdose. Defaults to \code{NULL}, the \code{tox_limit}
#'   of the scenarios or of \code{truth}, and the target for scenarios of
#'   \code{\link{random_tox_scenarios}}.
#'
#' @param keep_trials
#'   Logical scalar. Whether to keep the dose selected and the numbers of
#'   patients, DLTs and responses per dose of every trial. Defaults to
#'   \code{FALSE}.
#'
#' @param seed
#'   Integer scalar or \code{NULL}. Random seed; the state of the random
#'   number generator is restored on exit. Defaults to 123. Use \code{NULL} to
#'   continue the current random number stream.
#'
#' @param paired
#'   Logical scalar. Whether the simulated patients are the same as in other
#'   designs with the same seed and number of trials, as described in
#'   \code{\link{oc_difference}}. Defaults to \code{FALSE}.
#'
#' @return
#'   An object of class \code{random_oc}, a list with
#'   \item{oc}{Data frame of the averages: one row for all scenarios, and one
#'     for each position of the correct dose. The columns are
#'     \code{scenario} (the group), \code{n_scenarios} and the quantities of
#'     \code{\link{oc_compare}} from \code{pct_correct} to \code{duration}.}
#'   \item{se}{Data frame of the same form with the standard errors.}
#'   \item{by_scenario}{Data frame with one row per scenario: its name, its
#'     group and the same quantities.}
#'   \item{design, target_type}{The name of the design, and whether it selects
#'     an MTD or an OBD.}
#'   \item{p_true}{Matrix of the DLT probabilities, one row per scenario.}
#'   \item{true_values, correct, strata}{List of the true values given to the
#'     design, a logical matrix that marks the correct doses, and the level of
#'     the correct dose when the levels took turns (\code{balanced = TRUE}),
#'     otherwise \code{NULL}; one row or element per scenario.}
#'   \item{overdose_cutoff, n_scenarios, n_trials, settings}{The settings;
#'     \code{settings} holds the arguments of the design.}
#'   \item{trials}{With \code{keep_trials = TRUE}, a list with the vector
#'     \code{scenario}, \code{selected}, the dose selected in every trial (its
#'     number, combinations counted column by column, or \code{NA}),
#'     \code{n_pts}, \code{n_tox} and \code{n_resp}, matrices with the
#'     patients, DLTs and responses per dose, and \code{duration}; what the
#'     design does not record is \code{NULL}.}
#'   It has \code{print()} and \code{plot()} methods. Several results go to
#'   \code{\link{oc_compare}} and \code{\link{oc_difference}}.
#'
#' @details
#'   The true values are used to draw the outcomes of the patients only. The
#'   decisions of a design never depend on them, so that they can change from
#'   trial to trial inside the engine. With \code{paired = TRUE}, the trials
#'   of scenario \eqn{s} are the trials \eqn{(s - 1) m + 1}, ..., \eqn{s m} of
#'   the simulation function with the true values of that scenario, where
#'   \eqn{m} is \code{n_trials}. More than 200,000 trials are simulated in
#'   blocks of that size, and the blocks after the first one have seeds
#'   derived from \code{seed}.
#'
#'   A quantity averaged over random scenarios varies with the scenarios and
#'   with the trials. For the same total number of trials, one trial in each
#'   scenario therefore gives the smallest standard error. More trials per
#'   scenario are needed to see how a quantity varies between scenarios, for
#'   example the percentage of correct selection in \code{by_scenario}. The
#'   standard errors cover both sources of variation. For scenarios whose
#'   correct doses were spread evenly over the dose levels
#'   (\code{balanced = TRUE}), those of the averages over all scenarios are the
#'   standard errors of a sample stratified by the level, since the number of
#'   scenarios per level does not vary. Otherwise the scenarios count as a
#'   random sample.
#'
#'   Scenarios without a correct dose do not count for \code{pct_correct}. The
#'   percentages of the patients are ratios of the averages over all scenarios,
#'   not averages of the ratios.
#'
#'   The correct doses of generated scenarios belong to the scenarios and not
#'   to the design. In scenarios of \code{\link{random_tox_resp_scenarios}} the
#'   OBD has the highest utility for the scores \code{psi00} and \code{psi11}
#'   of that function, and is not found again when a design has other scores or
#'   another \code{target_resp}.
#'
#'   The correct MTD is the dose closest to the target, so in many random
#'   scenarios its DLT probability is above the target. With the default
#'   \code{overdose_cutoff}, selecting it is then both a correct selection and
#'   an overdose, and the two percentages can add up to more than 100.
#'
#'   For the waterfall design, a selection is correct when all the MTDs agree
#'   with the true contour, patients at the correct dose are those treated on
#'   the contour as in \code{\link{sim_waterfall}}, and an overdose is selected
#'   when one of the MTDs is an overdose.
#'
#'   The 3+3 design needs no simulation: with \code{design = oc_3p3}, the
#'   quantities of every scenario are exact, and the standard errors come from
#'   the choice of the scenarios alone.
#'
#' @references
#'   Liu, S. and Yuan, Y. (2015). Bayesian optimal interval designs for phase I
#'   clinical trials. Journal of the Royal Statistical Society: Series C, 64,
#'   507-523. \doi{10.1111/rssc.12089}
#'
#'   Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
#'   Bayesian optimal interval design using efficacy and toxicity outcomes for
#'   dose optimization. Pharmaceutical Statistics, 24, e2470.
#'   \doi{10.1002/pst.2470}
#'
#' @examples
#' # BOIN and 3+3 over 5,000 random scenarios
#' scenarios <- random_tox_scenarios(n_scenarios = 5000, n_doses = 5,
#'                                   target = 0.30)
#' boin <- sim_random_scenarios(sim_boin, scenarios, target = 0.30,
#'                              n_cohort = 10, cohort_size = 3)
#' boin
#' three <- sim_random_scenarios(oc_3p3, scenarios)
#' oc_compare(BOIN = boin, "3+3" = three)
#'
#' # A design with a DLT and a response per patient
#' scenarios <- random_tox_resp_scenarios(n_scenarios = 1000, n_doses = 5,
#'                                        target = 0.30, target_resp = 0.25)
#' sim_random_scenarios(sim_boin12, scenarios, target = 0.30,
#'                      target_resp = 0.25, n_cohort = 12, cohort_size = 3)
#'
#' # Scenarios given as a list
#' scen <- list(list(p_true = c(0.05, 0.15, 0.30, 0.45)),
#'              list(p_true = c(0.30, 0.40, 0.50, 0.60)))
#' sim_random_scenarios(sim_boin, scen, n_trials = 500, target = 0.30,
#'                      n_cohort = 10, cohort_size = 3,
#'                      truth = oc_scenarios(scen, target = 0.30))
#'
#' @seealso \code{\link{random_tox_scenarios}},
#'   \code{\link{random_tox_resp_scenarios}}, \code{\link{plot.random_oc}},
#'   \code{\link{oc_compare}}, \code{\link{oc_difference}}
#'
#' @export
sim_random_scenarios <- function(design, scenarios, n_trials = 1, ...,
                                 truth = NULL, overdose_cutoff = NULL,
                                 keep_trials = FALSE, seed = 123,
                                 paired = FALSE) {

  call_expr <- match.call()
  des <- random_design(design)
  check_count(n_trials, "n_trials", 1L)
  check_flag(keep_trials, "keep_trials")
  check_flag(paired, "paired")
  args <- list(...)
  random_check_args(args, des)
  input <- random_truth_rows(scenarios, des)
  n_scenarios <- length(input$names)
  target <- args[["target"]]
  generated <- inherits(scenarios, "random_scenarios")
  # The target of designs with grades is not a DLT probability.
  made_for <- if (generated) scenarios$target else if ("p_true" %in% des$truth)
    attr(truth, "target")
  if (is.numeric(target) && length(target) == 1L &&
      isTRUE(abs(target - made_for) > 1e-8)) {
    warning(if (generated) "the scenarios were generated" else
              "'truth' was made", " for a target of ", made_for, ", not ",
            target, call. = FALSE)
  }

  find_cells <- function(set) {
    if (des$name == "sim_waterfall") {
      return(random_waterfall_cells(input, target, overdose_cutoff))
    }
    random_truth_cells(scenarios, truth, overdose_cutoff, input, set)
  }

  if (des$name == "oc_3p3") {
    if (keep_trials || paired || n_trials > 1) {
      stop("the 3+3 design is not simulated; leave out 'n_trials', ",
           "'keep_trials' and 'paired'", call. = FALSE)
    }
    set <- list(design = "3+3", target_type = "MTD", type = "single")
    cells <- find_cells(set)
    by <- random_oc_3p3(cells, args)
    trials <- seed <- NULL
    n_trials <- NA_integer_
  } else {
    # Blocks of whole scenarios
    per_block <- max(1L, as.integer(200000 %/% n_trials))
    block <- (seq_len(n_scenarios) - 1L) %/% per_block + 1L
    n_blocks <- max(block)
    seeds <- rep(list(NULL), n_blocks)
    if (!is.null(seed)) {
      seeds <- as.list(random_seeds(seed, n_blocks))
      seeds[[1L]] <- seed
    }
    by <- kept <- vector("list", n_blocks)
    for (b in seq_len(n_blocks)) {
      at <- which(block == b)
      found <- random_run(des, args, input, at, n_trials, seeds[[b]], paired)
      if (b == 1L) {
        set <- found$set
        cells <- find_cells(set)
      }
      if (any(abs(found$set$p_true - cells$p_true[at[1L], ]) > 1e-10)) {
        stop("the DLT probabilities of scenario '", input$names[at[1L]],
             "' differ between the design and 'truth'", call. = FALSE)
      }
      found$contour <- cells$contour[at, , drop = FALSE]
      by[[b]] <- random_by_scenario(found, cells$correct[at, , drop = FALSE],
                                    cells$over[at, , drop = FALSE])
      if (keep_trials) {
        kept[[b]] <- found[setdiff(names(found), c("set", "contour"))]
      }
    }
    by <- do.call(rbind, by)
    trials <- if (keep_trials) {
      stack <- function(what, bind) {
        do.call(bind, lapply(kept, `[[`, what))
      }
      list(scenario = rep(seq_len(n_scenarios), each = n_trials),
           selected = stack("selected", if (is.matrix(found$selected)) rbind
                            else c),
           n_pts = stack("n_pts", rbind), n_tox = stack("n_tox", rbind),
           n_resp = stack("n_resp", rbind), duration = stack("duration", c))
    }
  }

  group <- random_group(
    if (is.null(cells$contour)) cells$correct else cells$contour,
    set$target_type, set$type
  )
  strata <- random_strata(scenarios)
  tables <- random_oc_tables(by, group, strata)
  by <- cbind(data.frame(scenario = input$names, group = group,
                         stringsAsFactors = FALSE), by)
  rownames(by) <- NULL
  structure(
    list(oc = tables$oc, se = tables$se, by_scenario = by,
         design = set$design, target_type = set$target_type, type = set$type,
         p_true = cells$p_true, true_values = input$rows,
         correct = if (is.null(cells$contour)) cells$correct else
           cells$contour,
         strata = strata, overdose_cutoff = cells$overdose_cutoff,
         n_scenarios = n_scenarios, n_trials = n_trials,
         settings = c(args, list(fun = des$name, seed = seed,
                                 paired = paired)),
         trials = trials, call = call_expr),
    class = "random_oc"
  )
}
