#' Averages over All Scenarios and over Groups of Them
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}} and
#'   \code{\link{oc_compare}}.
#'
#' @param by Data frame \code{by_scenario} of a \code{random_oc} object.
#' @param group Factor with the group of every scenario.
#'
#' @return
#'   List with the data frames \code{oc}, the averages, and \code{se}, their
#'   standard errors, with one row for all scenarios and one per group when
#'   there are several, and the columns \code{scenario}, \code{n_scenarios} and
#'   those named as \code{oc_metric_labels()}.
#'
#' @noRd
random_oc_tables <- function(by, group) {
  metrics <- names(oc_metric_labels())
  members <- list("All scenarios" = seq_len(nrow(by)))
  if (nlevels(group) > 1L) {
    members <- c(members, split(seq_len(nrow(by)), group))
  }
  mean_se <- lapply(members, function(i) {
    x <- random_contributions(by[i, , drop = FALSE])
    # Scenarios without a correct dose do not count for its selection.
    n <- colSums(!is.na(x))
    list(mean = ifelse(n > 0, colMeans(x, na.rm = TRUE), NA_real_),
         se = apply(x, 2L, stats::sd, na.rm = TRUE) / sqrt(n))
  })
  bind <- function(what) {
    values <- do.call(rbind, lapply(mean_se, `[[`, what))
    colnames(values) <- metrics
    data.frame(scenario = factor(names(members), levels = names(members)),
               n_scenarios = lengths(members, use.names = FALSE),
               values, row.names = NULL)
  }
  list(oc = bind("mean"), se = bind("se"))
}
