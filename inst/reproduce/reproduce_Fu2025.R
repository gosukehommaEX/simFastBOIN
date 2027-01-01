# Reproduction of Fu, Zhou and Lee (2025) with simFastBOIN
#
# Fu C, Zhou S, Lee JJ. Posterior predictive design for phase I clinical
# trials. Journal of the American Statistical Association 2025; 120(552):
# 2646-2657. doi:10.1080/01621459.2025.2484044.
#
#   Table 1    decision boundaries for a target of 0.25
#   Table 2    averages over random scenarios with four or six doses and 30,
#              36, 60 or 96 patients, for the targets 0.20, 0.25 and 0.30
#   Table 3    four scenarios of six doses, 36 patients, target 0.25
#   Table A1   the same with the target 0.20
#   Table A2   averages over random scenarios with three doses and 18 patients,
#              for six targets and eight sets of losses
#
# The trials have cohorts of one patient and start with a titration. The PoP
# and the BOIN design are compared; the article also shows the Keyboard design
# and the CRM, which are not in this package.
#
# The quantities of the random scenarios are the percentage of trials that
# select the MTD (PCS), the patients at the MTD in percent of the maximum
# sample size (PCA), the percentage of trials with more than 70 percent of
# this number above the MTD (risk of overdosing), the percentage of trials
# that select a dose above the MTD (POS) and the number of patients.
#
# The article eliminates a dose from the selection of the MTD when it has at
# least three patients and too many DLTs. Table A1 shows that the simulations
# apply this rule to any number of patients, as the program of the authors
# does: with a target of 0.20, trials that end after two DLTs among two
# patients at the lowest dose select no dose. This is n_elimination = 1 in
# sim_pop(), whose default is 3.
#
# The random scenarios follow the algorithm of Section 5.1 of the article and
# come from random_tox_scenarios(); sim_random_scenarios() simulates them. The
# program of the authors (https://github.com/staceyfu1029/PoP-design, file
# JASA/code/Skeleton list.R) also asks for a dose with a DLT probability within
# 0.05 of the target, which the article does not say. This condition is used
# here; without it the percentages of correct selection are higher.
#
# Table A2 prints 0.2 for one of the two values of the loss b3. The text of the
# appendix has 0.15, which is used here and agrees with the published values;
# 0.2 does not.
#
# A cell of Table 1 is judged PASS when it is equal to the published one. The
# other cells are judged PASS when they lie within
#
#   4 x SE(published - reproduced) + 0.05
#
# of the published value, and FAIL otherwise. The standard error comes from
# the binomial proportions and the simulated trials (Tables 3 and A1, 20,000
# published trials) or from the differences between the random scenarios
# (Tables 2 and A2, 10,000 published scenarios).
#
# Usage, from the package root (less than a minute):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Fu2025.R")
#   res <- run_reproduce_fu2025()
#   table(res$item, res$judgement)
#
# The judgements are written to inst/reproduce/results/reproduce_Fu2025.csv.

# The cells of the tables: inst/reproduce/fu2025-tables.csv.
fu2025_tables <- function(path = file.path("inst", "reproduce",
                                           "fu2025-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

fu2025_scenarios <- function() {
  list(
    "Scenario 1" = c(0.25, 0.35, 0.50, 0.60, 0.70, 0.80),
    "Scenario 2" = c(0.10, 0.25, 0.40, 0.60, 0.70, 0.80),
    "Scenario 3" = c(0.05, 0.10, 0.25, 0.32, 0.50, 0.60),
    "Scenario 4" = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.25)
  )
}

# The arguments of one design with the settings of the article, for one
# scenario or, with fun = sim_random_scenarios, for many.
fu2025_design <- function(design, target, n_max, cutoff = pop_cutoff()) {
  if (design == "PoP") {
    list(target = target, n_cohort = n_max, cohort_size = 1,
         titration = TRUE, cutoff_transition = cutoff[["transition"]],
         cutoff_exclusion = cutoff[["exclusion"]], n_elimination = 1)
  } else {
    # No stop for the number of patients at a dose.
    list(target = target, n_cohort = n_max, cohort_size = 1,
         titration = TRUE, n_earlystop = n_max + 1)
  }
}

# Percentage of trials with more than 70 percent of the patients above the
# MTD, in every trial 0 or 100. mtd is a number or has one element per trial.
fu2025_risk <- function(n_pts, mtd, n_max) {
  above <- col(n_pts) > mtd
  100 * (rowSums(n_pts * above) > 0.7 * n_max)
}

fu2025_rows <- function(table, target, setting, design, quantity, published,
                        reproduced, tolerance) {
  within <- abs(published - reproduced) <= tolerance + 1e-12
  data.frame(
    item = table, target = target, setting = setting, design = design,
    quantity = quantity, published = published,
    reproduced = round(reproduced, 2), tolerance = round(tolerance, 2),
    judgement = ifelse(within, "PASS", "FAIL"), stringsAsFactors = FALSE
  )
}

fu2025_table1 <- function(tab) {
  bound <- as.data.frame(pop_boundary(target = 0.25, max_n = 30))
  names(bound) <- c("n", "b_esc", "b_deesc", "b_low", "b_elim")
  n <- as.integer(sub(" patients", "", tab$setting))
  reproduced <- mapply(function(i, q) bound[i, q], n, tab$quantity)
  same <- is.na(tab$published) == is.na(reproduced) &
    (is.na(reproduced) | tab$published == reproduced)
  out <- fu2025_rows(tab$table, tab$target, tab$setting, tab$design,
                     tab$quantity, tab$published, unname(reproduced), 0)
  out$judgement <- ifelse(same, "PASS", "FAIL")
  out
}

# Tables 3 and A1: tab holds the cells of one scenario and one design.
fu2025_scenario <- function(tab, n_trials, seed, n_pub = 20000) {
  p_true <- fu2025_scenarios()[[tab$setting[1L]]]
  target <- tab$target[1L]
  simulate <- if (tab$design[1L] == "PoP") sim_pop else sim_boin
  oc <- do.call(simulate, c(
    list(p_true = p_true, n_trials = n_trials, keep_trials = TRUE,
         seed = seed),
    fu2025_design(tab$design[1L], target, 36)
  ))
  # The article counts 0.25 as the MTD for the target 0.20, too.
  risk <- fu2025_risk(oc$trials$n_pts, which(p_true == 0.25), 36)
  reproduced <- c(oc$sel_percent, oc$percent_no_mtd, mean(risk),
                  oc$n_pts_dose)
  p <- (tab$published[1:8] + reproduced[1:8]) / 200
  sd_trial <- c(100 * sqrt(p * (1 - p)), apply(oc$trials$n_pts, 2, stats::sd))
  fu2025_rows(tab$table, target, tab$setting, tab$design, tab$quantity,
              tab$published, unname(reproduced),
              4 * sd_trial * sqrt(1 / n_pub + 1 / n_trials) + 0.05)
}

# Tables 2 and A2: tab holds the cells of one design, target and setting.
fu2025_average <- function(tab, scenarios, n_max, cutoff, n_trials, seed,
                           n_pub = 10000) {
  target <- tab$target[1L]
  simulate <- if (tab$design[1L] == "PoP") sim_pop else sim_boin
  oc <- do.call(sim_random_scenarios, c(
    list(design = simulate, scenarios = scenarios, n_trials = n_trials,
         keep_trials = TRUE, seed = seed),
    fu2025_design(tab$design[1L], target, n_max, cutoff)
  ))
  # One row per scenario
  by_scenario <- function(x) colMeans(matrix(x, nrow = n_trials))
  mtd <- scenarios$mtd[oc$trials$scenario]
  selected <- oc$trials$selected
  each <- cbind(
    oc$by_scenario$pct_correct, 100 * oc$by_scenario$n_pts_correct / n_max,
    by_scenario(fu2025_risk(oc$trials$n_pts, mtd, n_max)),
    by_scenario(100 * (!is.na(selected) & selected > mtd)),
    oc$by_scenario$total_n_pts
  )
  quantity <- c("PCS (%)", "PCA (%)", "Risk of overdosing (%)", "POS (%)",
                "Patients")
  k <- match(tab$quantity, quantity)
  se <- apply(each, 2, stats::sd) * sqrt(1 / nrow(each) + 1 / n_pub)
  fu2025_rows(tab$table, target, tab$setting, tab$design, tab$quantity,
              tab$published, colMeans(each)[k], 4 * se[k] + 0.05)
}

# Cutoffs for a setting of Table A2 such as "b1 = 0.2, b2 = 2/3, b3 = 1/6".
fu2025_cutoff <- function(setting) {
  if (!nzchar(setting)) return(pop_cutoff())
  part <- strsplit(strsplit(setting, ", ")[[1L]], " = ")
  loss <- vapply(part, function(z) {
    x <- as.numeric(strsplit(z[2L], "/")[[1L]])
    if (length(x) == 2L) x[1L] / x[2L] else x
  }, numeric(1L))
  pop_cutoff(loss[1L], loss[2L], loss[3L])
}

run_reproduce_fu2025 <- function(n_trials = 50000, n_scenarios = 10000,
                                 n_trials_random = 10, seed = 123,
                                 out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_pop", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- fu2025_tables()
  tab$setting[is.na(tab$setting)] <- ""
  res <- list(fu2025_table1(tab[tab$table == "Table 1", ]))

  fixed <- tab[tab$table %in% c("Table 3", "Table A1"), ]
  key <- paste(fixed$table, fixed$setting, fixed$design)
  res <- c(res, lapply(split(fixed, factor(key, unique(key))), fu2025_scenario,
                       n_trials = n_trials, seed = seed))

  random <- tab[tab$table %in% c("Table 2", "Table A2"), ]
  key <- paste(random$table, random$target, random$setting, random$design)
  size <- c("K = 4, N = 30" = 4, "K = 6, N = 36" = 6, "K = 6, N = 60" = 6,
            "K = 6, N = 96" = 6)
  drawn <- list()
  for (z in split(random, factor(key, unique(key)))) {
    average <- z$table[1L] == "Table 2"
    n_doses <- if (average) size[[z$setting[1L]]] else 3
    n_max <- if (average) as.integer(sub(".*N = ", "", z$setting[1L])) else 18
    # The designs and the losses are compared in the same random scenarios.
    id <- paste(n_doses, z$target[1L])
    if (is.null(drawn[[id]])) {
      drawn[[id]] <- random_tox_scenarios(
        n_scenarios = n_scenarios, n_doses = n_doses, target = z$target[1L],
        balanced = FALSE, max_distance = 0.05, seed = seed + length(drawn)
      )
    }
    cutoff <- fu2025_cutoff(if (average) "" else z$setting[1L])
    res[[length(res) + 1L]] <- fu2025_average(z, drawn[[id]], n_max, cutoff,
                                              n_trials_random, seed)
  }

  res <- do.call(rbind, res)
  rownames(res) <- NULL
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Fu2025.csv"),
                   row.names = FALSE)
  res
}
