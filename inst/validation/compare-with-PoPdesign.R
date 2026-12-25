# Comparison of pop_boundary() and sim_pop() with the 'PoPdesign' package
#
# PoPdesign (version 1.1.0) is the package of the authors of the PoP design of
# Fu, Zhou and Lee (2025). Two things are compared.
#
#   Boundaries. PoPdesign::get.boundary.pop() and pop_boundary() for 12 targets
#   from 0.05 to 0.60, four pairs of cutoffs and 1 to 60 patients. A row of the
#   result has the number of boundary values, the sample size included, and how
#   many of them are equal. It is judged PASS when all are equal.
#
#   Operating characteristics. PoPdesign::get.oc.pop() and sim_pop() in the
#   four scenarios of Table 3 of the article with 12 cohorts of 3 patients, with
#   and without titration. The two draw their random numbers in different ways
#   and are compared in distribution. A cell (selection percentage or average
#   number of patients of a dose, or the percentage of trials without MTD) is
#   judged PASS when the two values lie within four standard errors of the
#   difference between two independent simulations of n_trials trials, plus
#   0.005, and FAIL otherwise.
#
# The selection of the MTD differs in one detail. The reference smooths the DLT
# rates of all doses and then leaves the eliminated ones out; the BOIN package
# and sim_pop() smooth the rates of the remaining doses. The selected dose
# differs in few data sets, and not visibly in the operating characteristics.
#
# Usage, from the package root (less than two minutes):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Fu2025.R")
#   source("inst/validation/compare-with-PoPdesign.R")
#   res <- run_compare_with_popdesign()
#   table(res$design, res$judgement)
#
# The judgements are written to
# inst/validation/results/compare-with-PoPdesign.csv.

compare_popdesign_boundaries <- function(max_n = 60) {
  cutoffs <- rbind(c(2.5, 5 / 24), c(2.2, 0.3), c(2.65, 0.1), c(2, 0.5))
  grid <- expand.grid(target = seq(0.05, 0.60, by = 0.05), k = 1:4)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    target <- grid$target[i]
    cutoff <- cutoffs[grid$k[i], ]
    ref <- PoPdesign::get.boundary.pop(
      target = target, n = max_n, cohortsize = 1, cutoff = cutoff[1L],
      cutoff_e = cutoff[2L]
    )$out.full.boundary
    b <- pop_boundary(target, max_n, cutoff_transition = cutoff[1L],
                      cutoff_exclusion = cutoff[2L])
    ours <- rbind(b$n, b$b_esc, b$b_deesc, b$b_low, b$b_elim)
    stopifnot(identical(dim(ref), dim(ours)))
    same <- is.na(ref) == is.na(ours) & (is.na(ours) | ref == ours)
    data.frame(
      item = paste("Target", format(target, nsmall = 2)),
      design = "Boundaries",
      quantity = paste("Equal values, cutoffs", signif(cutoff[1L], 3), "and",
                       signif(cutoff[2L], 3)),
      PoPdesign = length(ref), simFastBOIN = sum(same %in% TRUE),
      tolerance = 0, stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

compare_popdesign_trials <- function(n_trials, seed) {
  sc <- fu2025_scenarios()
  factor_se <- sqrt(2 / n_trials)
  rows <- list()
  for (titration in c(FALSE, TRUE)) {
    for (s in names(sc)) {
      ref <- PoPdesign::get.oc.pop(
        target = 0.25, n = 36, cohortsize = 3, titration = titration,
        skeleton = sc[[s]], n.trial = n_trials, seed = seed
      )
      ref_value <- c(100 * ref$sel.pct, ref$num.p)
      oc <- sim_pop(
        target = 0.25, p_true = sc[[s]], n_cohort = 12, cohort_size = 3,
        titration = titration, n_trials = n_trials, keep_trials = TRUE,
        seed = seed
      )
      ours <- c(unname(oc$sel_percent), oc$percent_no_mtd,
                unname(oc$n_pts_dose))
      p <- (ours[1:7] + ref_value[1:7]) / 200
      se <- c(100 * sqrt(p * (1 - p)) * factor_se,
              apply(oc$trials$n_pts, 2L, stats::sd) * factor_se)
      rows[[length(rows) + 1L]] <- data.frame(
        item = s,
        design = paste("Trials", if (titration) "with" else "without",
                       "titration"),
        quantity = c(paste0("Selection (%) DL", 1:6), "No MTD (%)",
                     paste0("Patients DL", 1:6)),
        PoPdesign = ref_value, simFastBOIN = ours, tolerance = 4 * se + 0.005,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

run_compare_with_popdesign <- function(n_trials = 10000, seed = 2025,
                                       out_dir = "inst/validation/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_pop", mode = "function") ||
      !exists("fu2025_scenarios", mode = "function")) {
    stop("run devtools::load_all() and source ",
         "inst/reproduce/reproduce_Fu2025.R first", call. = FALSE)
  }
  if (!requireNamespace("PoPdesign", quietly = TRUE)) {
    stop("install the 'PoPdesign' package first", call. = FALSE)
  }
  res <- rbind(compare_popdesign_boundaries(),
               compare_popdesign_trials(n_trials = n_trials, seed = seed))
  rownames(res) <- NULL
  within <- abs(res$PoPdesign - res$simFastBOIN) <= res$tolerance + 1e-12
  res$judgement <- ifelse(within, "PASS", "FAIL")
  res$PoPdesign <- round(res$PoPdesign, 3)
  res$simFastBOIN <- round(res$simFastBOIN, 3)
  res$tolerance <- round(res$tolerance, 3)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "compare-with-PoPdesign.csv"),
                   row.names = FALSE)
  res
}
