# Reproduction of Zhao et al. (2025) with simFastBOIN
#
# Zhao Y, Liu R, Lin J, Yuan Y. BARD: A seamless two-stage dose optimization
# design integrating backfill and adaptive randomization. Clinical Trials
# 2025; 22(4): 393-404. doi:10.1177/17407745251350596.
#
# The article compares BARD-BOIN with BOIN-SR (no backfill, simple
# randomization, stages not combined) in 8 scenarios of five doses and 4 of
# three doses: target 0.25, cohorts of 3 up to 30 patients (18 with three
# doses), 9 patients at a dose to stop, 12 to close the backfill, a window of
# one month, 3 patients per month, 40 patients in the second stage, a
# probability of 0.95 for the minimization, a margin of 0.05 and 30000 trials.
#
#   Tables 3, S1, S6, S7  true utility of the doses and intercepts of the
#                         logistic model
#   Tables 4 and S8       patients, duration, imbalance, correct OBD by the
#                         response rate (PCS1) and by the utility (PCS2), and
#                         the imbalance of a full Pocock-Simon randomization
#   Table S2              bias and mean squared error of the differences
#                         between the doses
#   Table S3              first stage
#
# The rows of BARD-BLRM and BLRM-SR (Bayesian logistic regression model in the
# first stage) and the sensitivity analyses shown only as figures are not
# compared.
#
# The article leaves these points open. They were found from the published
# numbers, see the help of sim_bard():
#
#   * the first stage is that of Zhao et al. (2024): times between arrivals
#     uniform, patients without an open dose turned away, and one DLT in three
#     patients does not de-escalate;
#   * when the MTD is the lowest dose, the second stage treats this dose alone,
#     up to 20 patients;
#   * the trial ends one month after the arrival of the last patient;
#   * the Pocock-Simon randomization of the benchmark has the probability 0.85
#     (section 6 of the supplementary material), not the 0.95 of BARD.
#
# The published PCS1 agrees with a comparison of the difference between the
# response rates with 0.05 in double precision, in which some differences
# equal to 0.05, such as 8/20 - 7/20, count as larger. simFastBOIN compares
# with a small tolerance, so that all of them select the lower dose. The INFO
# rows show PCS1 without the tolerance, and Scenario 4 of Table S8 with the
# response rate that its published values belong to.
#
# A cell is judged PASS when it lies within
#
#   4 x SE(published - reproduced) + half of the last published digit
#
# of the published value, where the variance of a percentage is that of a
# binomial proportion and that of an average comes from the simulated trials,
# and FAIL otherwise. The true utilities must agree within 0.1, the last
# published digit, because the article computes them from rounded response
# rates, and the intercepts must agree with the published response rates within
# their rounding. The cells outside this tolerance whose cause is known are
# listed in inst/validation/explained.csv and become EXPLAINED.
#
# Usage, from the package root (about one minute):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Zhao2025.R")
#   res <- run_reproduce_zhao2025()
#   table(res$design, res$judgement)
#
# The judgements are written to inst/reproduce/results/reproduce_Zhao2025.csv.

# The cells of the tables: inst/reproduce/zhao2025-tables.csv, written by a
# program from the text of the article and of its supplementary material.
zhao2025_tables <- function(path = file.path("inst", "reproduce",
                                             "zhao2025-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

zhao2025_true_utility <- function(sc) {
  100 * sc$p_resp * (1 - sc$p_true) + 50 * sc$p_resp * sc$p_true +
    30 * (1 - sc$p_resp) * (1 - sc$p_true)
}

# A scenario of Table 3 or of Table S6. The OBD, printed in bold there, is the
# dose with the highest utility among those that are not above the target.
zhao2025_scenario <- function(tab, table, s) {
  z <- tab[tab$table == table & tab$scenario == s, ]
  take <- function(quantity) z$value[z$quantity == quantity]
  sc <- list(p_true = take("DLT rate"), p_resp = take("Response rate"),
             utility = take("Utility"))
  u <- zhao2025_true_utility(sc)
  u[sc$p_true > 0.25] <- 0
  sc$obd <- which.max(u)
  sc
}

zhao2025_simulate <- function(sc, n_trials, seed, ...) {
  sim_bard(target = 0.25, p_true = sc$p_true, p_resp = sc$p_resp,
           n_cohort = if (length(sc$p_true) == 5L) 10 else 6, cohort_size = 3,
           window = 1, accrual_rate = 3, n_earlystop = 9,
           stay_on_1_of_3 = TRUE, accrual = "uniform", no_slot = "leave",
           n_trials = n_trials, keep_trials = TRUE, seed = seed, ...)
}

zhao2025_rows <- function(item, design, quantity, published, reproduced,
                          sd_trial, n, digits = 2, judged = TRUE,
                          n_pub = 30000) {
  # Averages over a part of the trials: the same part is assumed for the
  # published value.
  n_pub <- n_pub * n / max(n)
  tolerance <- 4 * sd_trial * sqrt(1 / n_pub + 1 / n) + 0.5 * 10^-digits
  within <- abs(published - reproduced) <= tolerance + 1e-12
  data.frame(
    item = item, design = design, quantity = quantity,
    published = published, reproduced = round(reproduced, digits + 1),
    tolerance = signif(tolerance, 3),
    judgement = if (judged) ifelse(within, "PASS", "FAIL") else "INFO",
    stringsAsFactors = FALSE
  )
}

zhao2025_sd_percent <- function(published, reproduced) {
  p <- (published + reproduced) / 200
  100 * sqrt(p * (1 - p))
}

# Tables 3, S1, S6 and S7: no simulation.
zhao2025_true_values <- function(tab, table, table_b, s, sc, oc) {
  dose <- paste0("DL", seq_along(sc$p_true))
  b <- tab$value[tab$table == table_b & tab$scenario == s]
  # The response rates are published with three digits.
  range_b <- vapply(c(-0.0005, 0.0005), function(shift) {
    bard <- sim_bard(0.25, sc$p_true, sc$p_resp + shift, n_cohort = 1,
                     cohort_size = 3, window = 1, accrual_rate = 3,
                     n_trials = 1)
    bard$intercept
  }, numeric(length(b)))
  rbind(
    data.frame(
      item = paste0(table, ", Scenario ", s), design = "", quantity =
        paste("Utility", dose), published = sc$utility,
      reproduced = round(zhao2025_true_utility(sc), 2), tolerance = 0.1,
      judgement = ifelse(abs(zhao2025_true_utility(sc) - sc$utility) <= 0.1,
                         "PASS", "FAIL"), stringsAsFactors = FALSE
    ),
    data.frame(
      item = paste0(table_b, ", Scenario ", s), design = "", quantity =
        paste("Intercept", dose), published = b,
      reproduced = round(oc$intercept, 4),
      tolerance = signif(apply(abs(range_b - oc$intercept), 1L, max) + 5e-4,
                         3),
      judgement = ifelse(b >= range_b[, 1L] - 5e-4 & b <= range_b[, 2L] + 5e-4,
                         "PASS", "FAIL"), stringsAsFactors = FALSE
    )
  )
}

# The data of the trials that the tables average.
zhao2025_trials <- function(oc) {
  tr <- oc$trials
  two <- which(tr$mtd > 1L)
  n <- apply(tr$outcome[two, , , drop = FALSE], c(1L, 2L), sum)
  share <- function(k) {
    100 * abs(tr$with_factor[two, 1L, k] / n[, 1L] -
                tr$with_factor[two, 2L, k] / n[, 2L])
  }
  list(two = two, n = n, imbalance = lapply(1:3, share),
       allocation = abs(n[, 1L] - n[, 2L]))
}

# Tables 4 and S8.
zhao2025_table4 <- function(tab, table, s, design, sc, oc, label = design,
                            judged = TRUE) {
  z <- tab[tab$table == table & tab$scenario == s & tab$design == design, ]
  tr <- zhao2025_trials(oc)
  n_trials <- oc$n_trials
  item <- paste0(table, ", Scenario ", s)
  value <- function(x) c(mean(x), stats::sd(x), length(x))
  pick <- function(quantity) z$value[z$quantity == quantity]

  balance <- rbind(value(tr$imbalance[[1L]]), value(tr$imbalance[[2L]]),
                   value(tr$imbalance[[3L]]), value(tr$allocation))
  if (design == "Pocock-Simon") {
    return(zhao2025_rows(item, design, z$quantity, z$value, balance[, 1L],
                         balance[, 2L], balance[, 3L]))
  }
  means <- rbind(value(rowSums(oc$trials$n_stage1 + oc$trials$n_stage2)),
                 value(oc$trials$duration), balance)
  pcs <- c(oc$sel_percent_margin[sc$obd], oc$sel_percent_utility[sc$obd])
  pub <- c(pick("PCS1 (%)"), pick("PCS2 (%)"))

  # PCS1 when the difference is compared with the margin in double precision
  x <- oc$trials$outcome[tr$two, , 3L] + oc$trials$outcome[tr$two, , 4L]
  final <- bard_select_obd(oc$trials$outcome[tr$two, , , drop = FALSE])
  both <- final$admissible_1 & final$admissible_2
  obd <- oc$trials$obd_margin
  low <- x[, 2L] / tr$n[, 2L] - x[, 1L] / tr$n[, 1L] <= 0.05
  obd[tr$two][both] <- (oc$trials$mtd[tr$two] - low)[both]
  plain <- 100 * sum(obd == sc$obd, na.rm = TRUE) / n_trials

  rbind(
    zhao2025_rows(item, label, z$quantity[1:6], z$value[1:6], means[, 1L],
                  means[, 2L], means[, 3L], judged = judged),
    zhao2025_rows(item, label, c("PCS1 (%)", "PCS2 (%)"), pub, pcs,
                  zhao2025_sd_percent(pub, pcs), n_trials, judged = judged),
    zhao2025_rows(item, paste(label, "(margin without tolerance)"),
                  "PCS1 (%)", pub[1L], plain,
                  zhao2025_sd_percent(pub[1L], plain), n_trials,
                  judged = FALSE)
  )
}

# Table S2.
zhao2025_table_s2 <- function(tab, s, design, sc, oc) {
  z <- tab[tab$table == "Table S2" & tab$scenario == s & tab$design == design, ]
  tr <- zhao2025_trials(oc)
  high <- oc$trials$mtd[tr$two]
  error <- function(columns, truth) {
    events <- apply(oc$trials$outcome[tr$two, , columns], c(1L, 2L), sum)
    events[, 1L] / tr$n[, 1L] - events[, 2L] / tr$n[, 2L] -
      (truth[high - 1L] - truth[high])
  }
  err <- list(error(3:4, sc$p_resp), error(c(1L, 3L), sc$p_true))
  zhao2025_rows(
    paste0("Table S2, Scenario ", s), design, z$quantity, z$value,
    c(oc$difference[, "bias"], oc$difference[, "mse"]),
    c(vapply(err, stats::sd, 1), vapply(err, function(e) stats::sd(e^2), 1)),
    length(tr$two), digits = 3
  )
}

# Table S3.
zhao2025_table_s3 <- function(tab, s, design, sc, oc) {
  z <- tab[tab$table == "Table S3" & tab$scenario == s & tab$design == design, ]
  tr <- oc$trials
  total <- rowSums(tr$n_stage1)
  forward <- 100 * mean(tr$mtd %in% c(sc$obd, sc$obd + 1L))
  out <- zhao2025_rows(
    paste0("Table S3, Scenario ", s), design, z$quantity[1:2], z$value[1:2],
    c(mean(total), forward),
    c(stats::sd(total), zhao2025_sd_percent(z$value[2L], forward)),
    oc$n_trials
  )
  if (nrow(z) == 2L) return(out)
  two <- which(tr$mtd > 1L)
  low <- tr$n_stage1[cbind(two, tr$mtd[two] - 1L)]
  high <- tr$n_stage1[cbind(two, tr$mtd[two])]
  # The numbers of the table have one or two digits.
  part <- zhao2025_rows(
    paste0("Table S3, Scenario ", s), design, z$quantity[3:5], z$value[3:5],
    c(mean(low), mean(high), mean(abs(low - high))),
    c(stats::sd(low), stats::sd(high), stats::sd(abs(low - high))),
    length(two), digits = 1
  )
  rbind(out, part)
}

reproduce_zhao2025_scenario <- function(tab, table, s, n_trials, seed) {
  sc <- zhao2025_scenario(tab, table, s)
  five <- table == "Table 3"
  results <- if (five) "Table 4" else "Table S8"
  bard <- zhao2025_simulate(sc, n_trials, seed)
  sr <- zhao2025_simulate(sc, n_trials, seed, backfill = FALSE,
                          combine_stages = FALSE, randomization = "simple")
  full <- zhao2025_simulate(sc, n_trials, seed, backfill = FALSE,
                            combine_stages = FALSE, prob_min = 0.85)
  out <- rbind(
    zhao2025_true_values(tab, table, if (five) "Table S1" else "Table S7", s,
                         sc, bard),
    zhao2025_table4(tab, results, s, "BARD-BOIN", sc, bard),
    zhao2025_table4(tab, results, s, "BOIN-SR", sc, sr),
    zhao2025_table4(tab, results, s, "Pocock-Simon", sc, full)
  )
  if (!five && s == 4L) {
    # The published values belong to a response rate of 0.152 at the lowest
    # dose, that of Scenario 2, and not to the 0.181 of Tables S6 and S7.
    sc$p_resp[1L] <- 0.152
    label <- ", response rate 0.152 at DL1"
    out <- rbind(
      out,
      zhao2025_table4(tab, results, s, "BARD-BOIN", sc,
                      zhao2025_simulate(sc, n_trials, seed),
                      paste0("BARD-BOIN", label), FALSE),
      zhao2025_table4(tab, results, s, "BOIN-SR", sc,
                      zhao2025_simulate(sc, n_trials, seed, backfill = FALSE,
                                        combine_stages = FALSE,
                                        randomization = "simple"),
                      paste0("BOIN-SR", label), FALSE)
    )
  }
  if (!five) return(out)
  rbind(
    out,
    zhao2025_table_s2(tab, s, "BARD-BOIN", sc, bard),
    zhao2025_table_s2(tab, s, "BOIN-SR", sc, sr),
    zhao2025_table_s3(tab, s, "BARD-BOIN", sc, bard),
    zhao2025_table_s3(tab, s, "BOIN-SR", sc, sr)
  )
}

# Judgements of FAIL listed in inst/validation/explained.csv, with the
# reason, become EXPLAINED.
zhao2025_apply_explained <- function(res, file,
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

run_reproduce_zhao2025 <- function(n_trials = 30000, seed = 123,
                                   out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_bard", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- zhao2025_tables()
  res <- c(
    lapply(1:8, function(s) {
      reproduce_zhao2025_scenario(tab, "Table 3", s, n_trials, seed)
    }),
    lapply(1:4, function(s) {
      reproduce_zhao2025_scenario(tab, "Table S6", s, n_trials, seed)
    })
  )
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  res <- zhao2025_apply_explained(res, "reproduce_Zhao2025.R")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Zhao2025.csv"),
                   row.names = FALSE)
  res
}
