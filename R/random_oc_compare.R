#' Compare Designs over the Same Random Scenarios
#'
#' @description
#'   Internal helper of \code{\link{oc_compare}} for results of
#'   \code{\link{sim_random_scenarios}}.
#'
#' @param found Result of \code{random_oc_collect()}.
#'
#' @return As \code{\link{oc_compare}}.
#'
#' @noRd
random_oc_compare <- function(found) {
  rows <- lapply(seq_along(found$sets), function(k) {
    x <- found$sets[[k]]
    oc <- random_oc_tables(x$by_scenario, found$group)$oc
    data.frame(design = found$designs[k], target_type = x$target_type,
               oc[names(oc) != "n_scenarios"], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$design <- factor(out$design, levels = found$designs)
  rownames(out) <- NULL
  structure(out, class = c("oc_compare", "data.frame"),
            overdose_cutoff = found$sets[[1L]]$overdose_cutoff,
            n_scenarios = found$sets[[1L]]$n_scenarios,
            n_with_correct = stats::setNames(
              vapply(found$sets, function(x) sum(rowSums(x$correct) > 0),
                     numeric(1)),
              found$designs
            ))
}
