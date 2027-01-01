#' Difference Between Designs over the Same Random Scenarios
#'
#' @description
#'   Internal helper of \code{\link{oc_difference}} for results of
#'   \code{\link{sim_random_scenarios}}. The designs are compared scenario by
#'   scenario.
#'
#' @param found Result of \code{random_oc_collect()}.
#' @param reference Integer scalar, the number of the reference design.
#' @param conf_level As in \code{\link{oc_difference}}.
#'
#' @return As \code{\link{oc_difference}}.
#'
#' @noRd
random_oc_difference <- function(found, reference, conf_level) {
  metrics <- names(oc_metric_labels())
  z_value <- stats::qnorm(1 - (1 - conf_level) / 2)
  sets <- found$sets
  ref <- sets[[reference]]
  std_error <- function(x) {
    apply(x, 2L, stats::sd, na.rm = TRUE) / sqrt(colSums(!is.na(x)))
  }
  average <- function(x) {
    out <- colMeans(x, na.rm = TRUE)
    out[is.nan(out)] <- NA_real_
    out
  }
  members <- list("All scenarios" = seq_len(ref$n_scenarios))
  if (nlevels(found$group) > 1L) {
    members <- c(members, split(members[[1L]], found$group))
  }

  rows <- list()
  for (g in names(members)) {
    i <- members[[g]]
    of_ref <- random_contributions(ref$by_scenario[i, , drop = FALSE])
    for (k in seq_along(sets)[-reference]) {
      # Stops when the trials are neither independent nor paired.
      oc_is_paired(sets[[k]], ref, found$designs[c(k, reference)])
      of_set <- random_contributions(
        sets[[k]]$by_scenario[i, , drop = FALSE]
      )
      value <- average(of_set)
      value_reference <- average(of_ref)
      difference <- value - value_reference
      se <- std_error(of_set - of_ref)
      se_independent <- sqrt(std_error(of_set)^2 + std_error(of_ref)^2)
      correlation <- vapply(seq_along(metrics), function(m) {
        both <- cbind(of_set[, m], of_ref[, m])
        both <- both[stats::complete.cases(both), , drop = FALSE]
        if (nrow(both) < 2L || any(apply(both, 2L, stats::sd) <= 0)) {
          return(NA_real_)
        }
        stats::cor(both)[1L, 2L]
      }, numeric(1))
      efficiency <- rep(NA_real_, length(metrics))
      some <- !is.na(se) & se > 0
      efficiency[some] <- (se_independent[some] / se[some])^2
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = g, design = found$designs[k],
        reference = found$designs[reference], metric = metrics,
        value = value, value_reference = value_reference,
        difference = difference, se = se, lower = difference - z_value * se,
        upper = difference + z_value * se, paired = TRUE,
        se_independent = se_independent, correlation = correlation,
        efficiency = efficiency, stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  out$scenario <- factor(out$scenario, levels = names(members))
  out$design <- factor(out$design, levels = found$designs[-reference])
  rownames(out) <- NULL
  structure(out, class = c("oc_difference", "data.frame"),
            overdose_cutoff = ref$overdose_cutoff, conf_level = conf_level,
            n_scenarios = ref$n_scenarios)
}
