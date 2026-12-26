# Reproduction of Sun and Tu (2025) with simFastBOIN
#
# Sun H, Tu J. PKBOIN-12: A Bayesian optimal interval phase I/II design
# incorporating pharmacokinetics outcomes to find the optimal biological dose.
# Pharmaceutical Statistics 2025; 24(2): e2444. doi:10.1002/pst.2444
#
# Table 1 gives, for a DLT limit of 0.35, the largest value of the effective
# number of patients without DLT at which TITE-PKBOIN-12 still de-escalates.
# With y DLTs observed it is y (1 / lambda_d - 1).
#
# Table 3 gives, for the 14 scenarios of Table 2 with six doses, the
# percentage of trials selecting each dose and no dose as the OBD, the
# average number of patients at each dose and the average duration, for
# BOIN12, PKBOIN-12, TITE-BOIN12 and TITE-PKBOIN-12: DLT limit 0.35, response
# limit 0.25, target PK value 6000, 15 cohorts of 3, three patients a month,
# windows of 30 and 60 days and 2000 trials. Table 4 gives the percentage of
# trials selecting the true OBD for five values of the effect of the PK value
# on the DLT and the response (pk_effect), for BOIN12 and PKBOIN-12.
#
# The program of the authors (https://github.com/EugeneHao/PKBOIN-12) takes
# as the lowest dose of the final selection the closest to the target PK
# value among the doses below it, and the article the closest among all the
# doses. The published numbers follow the program, so that the judged rows
# use pk_min_rule = "closest_below", and the rows with the rule of the
# article, the default of the package, are INFO. The patients arrive at equal
# intervals (accrual = "fixed") and the times to event are uniform
# (event_time = "uniform"), as in the program. The PK value of a patient does
# not matter to BOIN12 and TITE-BOIN12, which are simulated without it, so
# that their numbers are the same for every value of pk_effect.
#
# The article does not define the duration, which the program measures from
# the ends of both windows of the last cohort with one more day for each
# cohort; the durations here end with the last assessment and are INFO. The
# program also waits longer before a decision of the TITE versions: until more
# than half of the DLT assessments and of the response assessments at the
# current dose are completed, where the article and the package ask for half of
# them. The durations of BOIN12 and PKBOIN-12 come from their TITE versions
# waiting for every outcome (min_completed_share = 1).
#
# A cell of Tables 3 and 4 is judged PASS when it lies within
#
#   4 x SE(published - reproduced) + 0.05
#
# of the published value, where the variance of a percentage is that of a
# binomial proportion and that of a number of patients comes from the
# simulated trials, and FAIL otherwise. The cells outside this tolerance
# whose cause is known are listed in inst/validation/explained.csv and become
# EXPLAINED.
#
# Usage, from the package root (about two minutes):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Sun2025.R")
#   res <- run_reproduce_sun2025()
#   table(res$design, res$judgement)
#
# The judgements are written to inst/reproduce/results/reproduce_Sun2025.csv.

# The cells of the article: inst/reproduce/sun2025-tables.csv, written by a
# program from the text of the article.
sun2025_tables <- function(path = file.path("inst", "reproduce",
                                            "sun2025-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# The true values of a scenario, from Table 2.
sun2025_scenario <- function(tab, s) {
  take <- function(quantity) {
    z <- tab[tab$table == "Table 2" & tab$scenario %in% s &
               tab$quantity == quantity, ]
    z$value[order(z$dose)]
  }
  list(p_true = take("Toxicity"), p_resp = take("Efficacy"),
       pk_true = take("PK"), utility = take("Utility"))
}

# The true OBD: the dose with the highest utility among those with a DLT
# probability up to 0.35 and a response probability of 0.25 or more, 0 when
# there is none.
sun2025_true_obd <- function(sc) {
  ok <- which(sc$p_true <= 0.35 & sc$p_resp >= 0.25)
  if (length(ok) == 0L) return(0L)
  ok[which.max(sc$utility[ok])]
}

# Simulate a design of the article.
sun2025_simulate <- function(design, sc, n_trials, seed,
                             pk_min_rule = "closest_below", pk_effect = 1,
                             min_completed_share = 0.5) {
  args <- list(target = 0.35, target_resp = 0.25, p_true = sc$p_true,
               p_resp = sc$p_resp, n_cohort = 15, cohort_size = 3,
               n_trials = n_trials, keep_trials = TRUE, seed = seed)
  pk <- list(pk_true = sc$pk_true, pk_target = 6000,
             pk_min_rule = pk_min_rule, pk_effect = pk_effect)
  timing <- list(window = 30, resp_window = 60, accrual_rate = 3 / 30,
                 accrual = "fixed", event_time = "uniform",
                 min_completed_share = min_completed_share)
  switch(
    design,
    "BOIN12" = do.call(sim_boin12, args),
    "PKBOIN-12" = do.call(sim_pkboin12, c(args, pk)),
    "TITE-BOIN12" = do.call(sim_tite_boin12, c(args, timing)),
    "TITE-PKBOIN-12" = do.call(sim_tite_pkboin12, c(args, pk, timing))
  )
}

# Judge the reproduced values, with the standard deviation of a trial.
sun2025_rows <- function(item, design, quantity, published, reproduced,
                         sd_trial, n_trials, judged, n_pub = 2000) {
  tolerance <- 4 * sd_trial * sqrt(1 / n_pub + 1 / n_trials) + 0.05
  within <- abs(published - reproduced) <= tolerance + 1e-12
  data.frame(
    item = item, design = design, quantity = quantity,
    published = published, reproduced = round(reproduced, 2),
    tolerance = round(tolerance, 2),
    judgement = if (judged) ifelse(within, "PASS", "FAIL") else "INFO",
    stringsAsFactors = FALSE
  )
}

sun2025_sd_percent <- function(published, reproduced) {
  p <- (published + reproduced) / 200
  100 * sqrt(p * (1 - p))
}

reproduce_sun2025_table1 <- function(tab) {
  z <- tab[tab$table == "Table 1", ]
  dlt <- as.numeric(sub(".*DLTs = ", "", z$quantity))
  lambda_d <- pkboin12_simulate(0.35, 0.25, p_true = c(0.1, 0.2),
                                p_resp = c(0.3, 0.4), pk_true = c(1, 2),
                                pk_target = 2, n_cohort = 1,
                                cohort_size = 3,
                                n_trials = 1)$boundary$lambda_d
  value <- dlt * (1 / lambda_d - 1)
  data.frame(
    item = "Table 1", design = "TITE-PKBOIN-12", quantity = z$quantity,
    published = z$value, reproduced = round(value, 3), tolerance = 0.005,
    judgement = ifelse(abs(value - z$value) <= 0.005 + 1e-12, "PASS",
                       "FAIL"),
    stringsAsFactors = FALSE
  )
}

reproduce_sun2025_table3 <- function(tab, n_trials, seed) {
  runs <- data.frame(
    design = c("BOIN12", "PKBOIN-12", "TITE-BOIN12", "TITE-PKBOIN-12",
               "PKBOIN-12", "TITE-PKBOIN-12"),
    rule = rep(c("closest_below", "closest"), c(4L, 2L)),
    stringsAsFactors = FALSE
  )
  rows <- list()
  for (s in 1:14) {
    sc <- sun2025_scenario(tab, s)
    for (k in seq_len(nrow(runs))) {
      design <- runs$design[k]
      judged <- runs$rule[k] == "closest_below"
      oc <- sun2025_simulate(design, sc, n_trials, seed,
                             pk_min_rule = runs$rule[k])
      z <- tab[tab$table == "Table 3" & tab$scenario %in% s &
                 tab$design == design, ]
      take <- function(q) z$value[z$quantity == q]
      pub <- c(take("Selection (%)"), take("No OBD (%)"), take("Patients"))
      rec <- unname(c(oc$sel_percent, oc$percent_no_obd, oc$n_pts_dose))
      sd_trial <- c(sun2025_sd_percent(pub[1:7], rec[1:7]),
                    apply(oc$trials$n_pts, 2L, stats::sd))
      item <- paste0("Table 3, Scenario ", s)
      label <- paste0(design, if (!judged) " (PK rule of the article)")
      new <- sun2025_rows(
        item, label,
        c(paste0("Selection (%) DL", 1:6), "No OBD (%)",
          paste0("Patients DL", 1:6)),
        pub, rec, sd_trial, n_trials, judged
      )
      if (judged) {
        waiting <- oc
        if (!startsWith(design, "TITE")) {
          waiting <- sun2025_simulate(paste0("TITE-", design), sc, n_trials,
                                      seed, min_completed_share = 1)
        }
        days <- waiting$trials$duration / 30
        new <- rbind(new, sun2025_rows(
          item, label, "Duration (months)", take("Duration (months)"),
          mean(days), stats::sd(days), n_trials, FALSE
        ))
      }
      rows[[length(rows) + 1L]] <- new
    }
  }
  do.call(rbind, rows)
}

reproduce_sun2025_table4 <- function(tab, n_trials, seed) {
  rows <- list()
  for (s in 1:14) {
    sc <- sun2025_scenario(tab, s)
    obd <- sun2025_true_obd(sc)
    share <- function(oc) {
      if (obd == 0L) oc$percent_no_obd else unname(oc$sel_percent[obd])
    }
    boin12 <- share(sun2025_simulate("BOIN12", sc, n_trials, seed))
    for (g in c(0, 0.5, 1, 1.5, 2)) {
      pk <- share(sun2025_simulate("PKBOIN-12", sc, n_trials, seed,
                                   pk_effect = g))
      design <- paste0(c("BOIN12", "PKBOIN-12"), ", gP = ", g)
      z <- tab[tab$table == "Table 4" & tab$scenario %in% s, ]
      pub <- z$value[match(design, z$design)]
      rec <- c(boin12, pk)
      rows[[length(rows) + 1L]] <- sun2025_rows(
        paste0("Table 4, Scenario ", s, ", gP = ", g),
        c("BOIN12", "PKBOIN-12"), "True OBD selected (%)", pub, rec,
        sun2025_sd_percent(pub, rec), n_trials, TRUE
      )
    }
  }
  do.call(rbind, rows)
}

# Judgements of FAIL listed in inst/validation/explained.csv, with the
# reason, become EXPLAINED.
sun2025_apply_explained <- function(res, file,
                                    path = file.path("inst", "validation",
                                                     "explained.csv")) {
  res$reason <- ""
  if (!file.exists(path)) return(res)
  ex <- utils::read.csv(path, stringsAsFactors = FALSE)
  ex <- ex[ex$file == file, , drop = FALSE]
  key <- paste(paste(res$item, res$design, sep = ", "), res$quantity,
               sep = "\r")
  hit <- match(key, paste(ex$item, ex$quantity, sep = "\r"))
  use <- !is.na(hit) & res$judgement == "FAIL"
  res$judgement[use] <- "EXPLAINED"
  res$reason[use] <- ex$reason[hit[use]]
  res
}

run_reproduce_sun2025 <- function(n_trials = 10000, seed = 123,
                                  out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_pkboin12", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- sun2025_tables()
  res <- rbind(reproduce_sun2025_table1(tab),
               reproduce_sun2025_table3(tab, n_trials, seed),
               reproduce_sun2025_table4(tab, n_trials, seed))
  rownames(res) <- NULL
  res <- sun2025_apply_explained(res, "reproduce_Sun2025.R")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Sun2025.csv"),
                   row.names = FALSE)
  res
}
