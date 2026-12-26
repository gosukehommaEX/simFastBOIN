# Reproduction of Kojima and Takeda (2026) with simFastBOIN
#
# Kojima M, Takeda K. Multi-armed bandits backfill Bayesian optimal interval
# design. Journal of Biopharmaceutical Statistics 2026; 36(6): 1699-1712.
# doi:10.1080/10543406.2025.2602463.
#
# The supplemental tables compare the MAB-BOIN design with the BF-BOIN design
# in six scenarios of six doses: 12 cohorts of 3 patients, at most 12 patients
# at a dose, a target of 0.30 for the DLT rate, a lower limit of 0.25 for the
# response rate, one patient per 10 days, a DLT window of 30 days and 1000
# trials.
#
#   Table S3   response window of 45 days
#   Table S4   the same with a tenth of the DLT probabilities
#   Table S5   response window of 30 days
#   Table S6   the same with a tenth of the DLT probabilities
#
# Compared are the designs with the epsilon-greedy, the upper confidence bound
# and the Thompson sampling algorithm: the selection of every dose as the OBD,
# the percentage of the patients who are treated at the correct OBD (PPO) and
# above the MTD (PPT), the patients (TP) and the duration in months of 30 days
# (TD).
#
# Not compared are
#
#   * the fourth algorithm, Thompson sampling from a model of the response
#     rates. The article gives the coefficients of the model a multivariate
#     normal prior, but neither the article nor the supplement gives its
#     parameters or the sampling method. Its rows of Table S4 are those of
#     Table S6;
#   * the BF-BOIN design with the OBD selected by the utility, which the
#     article made up for the comparison.
#
# The article gives no program. The rules that it does not state were
# identified from these tables. The text and the example of the supplement
# take the backfill doses from the DLT rate of the current dose at every
# arrival, need no response and end with the last cohort, the default of
# sim_mab_boin(). The tables agree with the rules of the BF-BOIN-ET design in
# the package 'bfboinet' around the algorithms:
#
#   safe_range = "below", require_response = TRUE, backfill_extension = 100
#
# The judged rows use these settings. The rows with the rules of the text are
# INFO.
#
# The article calls PPT the percentage of the patients at toxic doses. The
# published values are the percentages of the patients above the MTD, the dose
# with the true DLT rate closest to 0.30, or the higher one of two equally close
# doses. In Scenarios 3 and 4 the MTD has a DLT rate of 0.35 and counts as not
# toxic. The package 'bfboinet', which has an author in common, reports the same
# quantity.
#
# A cell is judged PASS when it lies within
#
#   4 x SE(published - reproduced) + 0.05
#
# of the published value, where the variance of a percentage of trials is that
# of a binomial proportion and that of the other quantities comes from the
# simulated trials, and FAIL otherwise.
#
# Usage, from the package root (less than a minute):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Kojima2026.R")
#   res <- run_reproduce_kojima2026()
#   table(res$design, res$judgement)
#
# The judgements are written to
# inst/reproduce/results/reproduce_Kojima2026.csv.

# The cells of the tables: inst/reproduce/kojima2026-tables.csv.
kojima2026_tables <- function(path = file.path("inst", "reproduce",
                                               "kojima2026-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# Table S1, and the doses in bold, the correct OBD.
kojima2026_scenarios <- function() {
  list(
    p_true = rbind(c(5, 10, 15, 25, 45, 65), c(5, 10, 15, 20, 25, 30),
                   c(5, 15, 25, 35, 45, 55), c(5, 8, 22, 35, 55, 75),
                   c(20, 25, 30, 35, 40, 45), c(5, 10, 15, 20, 25, 30)) / 100,
    p_resp = rbind(c(5, 15, 25, 60, 65, 70), c(5, 25, 50, 45, 40, 35),
                   c(30, 70, 60, 50, 40, 30), c(30, 68, 70, 72, 74, 76),
                   c(65, 60, 55, 50, 45, 40), c(5, 25, 50, 60, 70, 80)) / 100,
    obd = c(4L, 3L, 2L, 2L, 1L, 6L),
    obd_low = c(6L, 3L, 2L, 6L, 1L, 6L)
  )
}

kojima2026_rows <- function(z, algorithm, sc, compatible, n_trials, seed,
                            n_pub = 1000) {
  s <- z$scenario
  low <- z$table %in% c("Table S4", "Table S6")
  p_true <- sc$p_true[s, ] * if (low) 0.1 else 1
  setting <- if (compatible) {
    list(safe_range = "below", require_response = TRUE,
         backfill_extension = 100)
  } else {
    list()
  }
  oc <- do.call(sim_mab_boin, c(
    list(target = 0.30, target_resp = 0.25, p_true = p_true,
         p_resp = sc$p_resp[s, ], n_cohort = 12, cohort_size = 3, window = 30,
         resp_window = if (z$table %in% c("Table S3", "Table S4")) 45 else 30,
         accrual_rate = 0.1, algorithm = algorithm, n_trials = n_trials,
         keep_trials = TRUE, seed = seed),
    setting
  ))
  tr <- oc$trials
  obd <- if (low) sc$obd_low[s] else sc$obd[s]
  total <- rowSums(tr$n_pts)
  distance <- abs(p_true - 0.30)
  mtd <- max(which(distance <= min(distance) + 1e-9))
  toxic <- rowSums(tr$n_pts[, seq_along(p_true) > mtd, drop = FALSE])
  share <- function(x) 100 * mean(x) / mean(total)
  published <- as.numeric(z[c(paste0("sel", 1:6), "ppo", "total_pts",
                              "duration", "ppt")])
  reproduced <- c(oc$sel_percent, share(tr$n_pts[, obd]), mean(total),
                  mean(tr$duration) / 30, share(toxic))
  p <- (published[1:6] + reproduced[1:6]) / 200
  # The ratio of two averages by the delta method.
  sd_share <- function(x) {
    100 * stats::sd(x - mean(x) / mean(total) * total) / mean(total)
  }
  sd_trial <- c(100 * sqrt(p * (1 - p)), sd_share(tr$n_pts[, obd]),
                stats::sd(total), stats::sd(tr$duration) / 30,
                sd_share(toxic))
  tolerance <- 4 * sd_trial * sqrt(1 / n_pub + 1 / n_trials) + 0.05
  within <- abs(published - reproduced) <= tolerance + 1e-12
  data.frame(
    item = paste0(z$table, ", Scenario ", s),
    design = paste0(z$design, if (!compatible) " (text)"),
    quantity = c(paste0("OBD selected (%) DL", 1:6), "PPO (%)", "Patients",
                 "Duration (months)", "PPT (%)"),
    published = published, reproduced = round(reproduced, 2),
    tolerance = round(tolerance, 2),
    judgement = if (compatible) ifelse(within, "PASS", "FAIL") else "INFO",
    stringsAsFactors = FALSE
  )
}

run_reproduce_kojima2026 <- function(n_trials = 10000, seed = 123,
                                     out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_mab_boin", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- kojima2026_tables()
  sc <- kojima2026_scenarios()
  algorithm <- c("BF-EG-BOIN" = "epsilon_greedy", "BF-UCB-BOIN" = "ucb",
                 "BF-TS-BOIN" = "thompson")
  tab <- tab[tab$design %in% names(algorithm), ]
  res <- lapply(c(TRUE, FALSE), function(compatible) {
    do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
      kojima2026_rows(tab[i, ], algorithm[[tab$design[i]]], sc, compatible,
                      n_trials, seed + i)
    }))
  })
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Kojima2026.csv"),
                   row.names = FALSE)
  res
}
