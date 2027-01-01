#' True Values of All Scenarios for a Design
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. Collect the
#'   arguments with true values of a simulation function over the scenarios.
#'
#' @param scenarios As in \code{\link{sim_random_scenarios}}.
#' @param des Result of \code{random_design()}.
#'
#' @return
#'   List with \code{rows}, one matrix per argument with one row per scenario,
#'   matrices column by column, \code{dims}, the dimensions of every argument
#'   (\code{NULL} for vectors), \code{names}, the names of the scenarios, and
#'   \code{p_true} and \code{p_resp}, the DLT and response probabilities when
#'   they are given.
#'
#' @noRd
random_truth_rows <- function(scenarios, des) {
  need <- des$truth
  if (inherits(scenarios, "random_scenarios")) {
    random_check_scenarios(scenarios)
    if (is.null(scenarios$p_resp) && "p_resp" %in% need) {
      stop(des$name, "() needs response probabilities; use ",
           "random_tox_resp_scenarios()", call. = FALSE)
    }
    if (des$name == "sim_uboin") need <- c("p_true", "p_resp")
    if (!all(need %in% c("p_true", "p_resp")) ||
        des$name %in% c("sim_boin_etc", "sim_boin_mc", "sim_comb_boin",
                        "sim_comb_boin12", "sim_tite_comb_boin12",
                        "sim_waterfall")) {
      stop("the scenarios for ", des$name, "() must be given as a list",
           call. = FALSE)
    }
    rows <- lapply(scenarios[need], unname)
    return(list(rows = rows, dims = vector("list", length(need)),
                names = paste("Scenario", seq_len(scenarios$n_scenarios)),
                p_true = rows$p_true))
  }

  if (!is.list(scenarios) || is.data.frame(scenarios) ||
      length(scenarios) == 0L) {
    stop("'scenarios' must be the result of random_tox_scenarios() or ",
         "random_tox_resp_scenarios(), or a list of scenarios",
         call. = FALSE)
  }
  scenarios <- lapply(scenarios, function(z) {
    if (is.numeric(z)) list(p_true = z) else z
  })
  if (!all(vapply(scenarios, is.list, logical(1)))) {
    stop("each scenario must be a list of true values, or a numeric vector ",
         "of DLT probabilities", call. = FALSE)
  }
  if (des$name == "sim_uboin") {
    need <- if (is.null(scenarios[[1L]][["p_outcome"]])) {
      c("p_true", "p_resp")
    } else {
      "p_outcome"
    }
  }
  collect <- function(name) {
    first <- scenarios[[1L]][[name]]
    same <- vapply(scenarios, function(z) {
      is.numeric(z[[name]]) && length(z[[name]]) == length(first) &&
        identical(dim(z[[name]]), dim(first)) && all(is.finite(z[[name]]))
    }, logical(1))
    if (is.null(first) || !all(same)) {
      stop("every scenario needs numeric values '", name, "' of the same ",
           "size", call. = FALSE)
    }
    matrix(unlist(lapply(scenarios, function(z) as.numeric(z[[name]])),
                  use.names = FALSE), nrow = length(scenarios), byrow = TRUE)
  }
  rows <- stats::setNames(lapply(need, collect), need)
  dims <- lapply(need, function(name) dim(scenarios[[1L]][[name]]))
  random_check_truth(rows, dims)

  nms <- names(scenarios)
  if (is.null(nms)) nms <- rep("", length(scenarios))
  own <- vapply(scenarios, function(z) {
    if (is.null(z[["name"]])) "" else as.character(z[["name"]])[1L]
  }, character(1))
  nms[nzchar(own)] <- own[nzchar(own)]
  nms[!nzchar(nms)] <- paste("Scenario", which(!nzchar(nms)))
  if (anyDuplicated(nms)) {
    stop("scenario names must be unique", call. = FALSE)
  }
  given <- function(name) {
    if (!is.null(rows[[name]])) return(rows[[name]])
    if (!is.null(scenarios[[1L]][[name]])) collect(name)
  }
  list(rows = rows, dims = dims, names = nms, p_true = given("p_true"),
       p_resp = given("p_resp"))
}
