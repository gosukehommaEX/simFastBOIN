# Reproduction of Sweeting et al. (2025) with simFastBOIN
#
# Sweeting M, Slade D, Jackson D, Brock K. Potential outcome simulation for
# efficient head-to-head comparison of adaptive dose-finding designs.
# Biometrics 2025; 81(1): ujaf012. doi:10.1093/biomtc/ujaf012.
#
#   Table 2        selection percentages of BOIN in four scenarios of four
#                  doses, 8 cohorts of 3 patients, target 0.25. The published
#                  values are exact and rounded to whole numbers
#   Section 4.4    two variants of BOIN12 in one scenario, with correlations of
#                  0, -0.5 and 0.5 between the DLT and the response
#   Web Table A3   the two variants in nine scenarios of Lin et al. (2020)
#
# The variants of BOIN12 differ in the cutoffs for the DLT rate (0.95 and 0.85)
# and for the response rate (0.90 and 0.80). They are simulated on the same
# patients with paired = TRUE and compared by oc_difference(). The efficiency
# is the factor by which independent simulations would need more trials.
#
# Table 2 is judged: PASS when the reproduced value lies within
# 0.5 + 4 x SE of the published one, FAIL otherwise.
#
# The other rows are INFO, because the designs are not the same. The article
# used the BOIN12 design of the package 'escalation', which differs from the
# article of Lin et al. (2020) and from sim_boin12():
#
#   * a dose that is found too toxic does not exclude the higher doses, and
#     only the current dose and its neighbors are checked for admissibility;
#   * a DLT rate at or above the de-escalation boundary always leads to the
#     next lower dose, admissible or not;
#   * the trial goes on at the lowest dose when neither the current nor the
#     next lower dose is admissible;
#   * the OBD is not checked for admissibility, and the isotonic regression
#     is not weighted by the number of patients;
#   * the trial stops as soon as any dose has 12 patients (in the text of the
#     article, the dose recommended next), whereas sim_boin12() stops when the
#     next cohort would stay at a dose with 12 patients. This rule alone
#     matters: with n_earlystop_rule = "simple" the efficiencies of Section 4.4
#     are about 34, 68 and 20, and with the default about 28, 53 and 17.
#
# The cutoffs therefore matter less there: the variants agree more often and
# the efficiency is higher. With the rules of that package, programmed apart
# from simFastBOIN, the same kind of latent variables gave efficiencies of 49,
# 111 and 28 for the published 48, 104 and 26 of Section 4.4.
#
# Case study 2 compares the CRM with mTPI-2, which are not in this package.
#
# Usage, from the package root (less than a minute):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Sweeting2025.R")
#   res <- run_reproduce_sweeting2025()
#   table(res$item, res$judgement)
#
# The judgements are written to
# inst/reproduce/results/reproduce_Sweeting2025.csv.

# The cells of the tables: inst/reproduce/sweeting2025-tables.csv.
sweeting2025_tables <- function(path = file.path("inst", "reproduce",
                                                 "sweeting2025-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

sweeting2025_boin_scenarios <- function() {
  list(
    "Scenario 1" = c(0.25, 0.35, 0.50, 0.60),
    "Scenario 2" = c(0.10, 0.25, 0.40, 0.60),
    "Scenario 3" = c(0.05, 0.10, 0.25, 0.32),
    "Scenario 4" = c(0.03, 0.04, 0.05, 0.25)
  )
}

# The scenario of Section 4.4 first, then those of Web Table A2, with the
# correct OBD of the article.
sweeting2025_boin12_scenarios <- function() {
  p_true <- rbind(
    c(0.05, 0.10, 0.15, 0.18, 0.45), c(0.05, 0.12, 0.27, 0.35, 0.50),
    c(0.05, 0.12, 0.27, 0.35, 0.50), c(0.03, 0.05, 0.20, 0.22, 0.45),
    c(0.05, 0.10, 0.15, 0.20, 0.27), c(0.03, 0.06, 0.10, 0.30, 0.45),
    c(0.02, 0.05, 0.10, 0.20, 0.30), c(0.01, 0.15, 0.20, 0.40, 0.50),
    c(0.15, 0.20, 0.25, 0.35, 0.45), c(0.03, 0.05, 0.07, 0.09, 0.11)
  )
  p_resp <- rbind(
    c(0.40, 0.50, 0.52, 0.53, 0.53), c(0.20, 0.35, 0.36, 0.37, 0.38),
    c(0.01, 0.05, 0.30, 0.60, 0.60), c(0.05, 0.10, 0.50, 0.68, 0.70),
    c(0.01, 0.05, 0.10, 0.20, 0.40), c(0.10, 0.20, 0.40, 0.45, 0.50),
    c(0.05, 0.15, 0.40, 0.40, 0.40), c(0.45, 0.45, 0.45, 0.65, 0.80),
    c(0.25, 0.55, 0.40, 0.30, 0.20), c(0.45, 0.30, 0.25, 0.20, 0.10)
  )
  scenarios <- lapply(seq_len(10L), function(i) {
    list(p_true = p_true[i, ], p_resp = p_resp[i, ])
  })
  names(scenarios) <- c("Case study 1", paste("Scenario", 1:9))
  list(scenarios = scenarios, obd = c(2, 2, 4, 4, 5, 3, 3, 1, 2, 1))
}

sweeting2025_table2 <- function(tab, n_trials, seed) {
  scenarios <- sweeting2025_boin_scenarios()
  rows <- lapply(names(scenarios), function(s) {
    # No stop for the number of patients at a dose.
    oc <- sim_boin(target = 0.25, p_true = scenarios[[s]], n_cohort = 8,
                   cohort_size = 3, n_earlystop = 25, n_trials = n_trials,
                   seed = seed, paired = TRUE)
    z <- tab[tab$table == "Table 2" & tab$setting == s, ]
    reproduced <- unname(c(oc$percent_no_mtd, oc$sel_percent))
    p <- reproduced / 100
    tolerance <- 0.5 + 4 * 100 * sqrt(p * (1 - p) / n_trials)
    data.frame(
      item = z$table, setting = s, quantity = z$quantity,
      published = z$published, reproduced = round(reproduced, 2),
      tolerance = round(tolerance, 2),
      judgement = ifelse(abs(z$published - reproduced) <= tolerance, "PASS",
                         "FAIL"),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# The two variants on the same patients.
sweeting2025_variants <- function(scenarios, obd, resp_cor, n_trials, seed) {
  variant <- function(cutoff_eli, cutoff_eli_resp) {
    sim_boin12_multi(
      target = 0.35, target_resp = 0.25, scenarios = scenarios, n_cohort = 12,
      cohort_size = 3, n_earlystop = 12, cutoff_eli = cutoff_eli,
      cutoff_eli_resp = cutoff_eli_resp, resp_cor = resp_cor,
      n_trials = n_trials, keep_trials = TRUE, seed = seed, paired = TRUE
    )
  }
  truth <- oc_scenarios(scenarios, target = 0.35, target_resp = 0.25,
                        true_obd = as.list(obd))
  d <- oc_difference("Variant 1" = variant(0.95, 0.90),
                     "Variant 2" = variant(0.85, 0.80), truth = truth)
  d[d$metric == "pct_correct", ]
}

sweeting2025_info <- function(tab, item, setting, d) {
  z <- tab[tab$table == item & tab$setting == setting, ]
  value <- c("Correct selection, Variant 1 (%)" = d$value_reference,
             "Correct selection, Variant 2 (%)" = d$value,
             "Difference (%)" = d$difference, "Correlation" = d$correlation,
             "Efficiency" = d$efficiency)
  data.frame(item = item, setting = setting, quantity = z$quantity,
             published = z$published,
             reproduced = round(unname(value[z$quantity]), 2),
             tolerance = NA_real_, judgement = "INFO",
             stringsAsFactors = FALSE)
}

run_reproduce_sweeting2025 <- function(n_trials = 100000, seed = 123,
                                       out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("oc_difference", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- sweeting2025_tables()
  res <- list(sweeting2025_table2(tab, n_trials, seed))

  case <- sweeting2025_boin12_scenarios()
  for (r in c(0, -0.5, 0.5)) {
    d <- sweeting2025_variants(case$scenarios[1L], case$obd[1L], r, n_trials,
                               seed)
    res[[length(res) + 1L]] <- sweeting2025_info(
      tab, "Section 4.4", paste("Case study 1, correlation", r), d
    )
  }
  d <- sweeting2025_variants(case$scenarios[-1L], case$obd[-1L], 0, n_trials,
                             seed)
  for (s in levels(d$scenario)) {
    res[[length(res) + 1L]] <- sweeting2025_info(tab, "Web Table A3", s,
                                                 d[d$scenario == s, ])
  }

  res <- do.call(rbind, res)
  rownames(res) <- NULL
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Sweeting2025.csv"),
                   row.names = FALSE)
  res
}
