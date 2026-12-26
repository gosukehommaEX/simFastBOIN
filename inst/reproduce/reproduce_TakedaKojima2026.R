# Reproduction of Takeda and Kojima (2026) with simFastBOIN
#
# Takeda K, Kojima M. A seamless dose-optimization design for monotherapy and
# combination therapy. Statistical Methods in Medical Research 2026; 35(12):
# 2597-2614. doi:10.1177/09622802261488216. Supplemental tables:
# arXiv:2608.18435v1.
#
# The article compares two versions of its design, BOIN-MC-1 (with backfill)
# and BOIN-MC-2 (without), with six other designs in 12 scenarios of five
# doses of drug A, alone (B0) and with two doses of drug B: DLT limit 0.30, at
# most 10 cohorts of 3 patients and 12 patients at a dose in a subtrial,
# windows of 28 days for the DLT and 56 days for the response, half of the
# events in the second half of the window and 10000 trials. The tables of the
# two versions are
#
#   Tables S1 to S4     correct OBDC, overdosing, patients and duration
#   Tables S5 to S16    selection by dose combination
#   Tables S17 to S28   patients by dose combination
#   Tables S29 to S31   correct MTD of drug A alone, MTDC of the two levels of
#                       drug B and OBD among the combinations
#   Tables S32 and S33  standard deviations of the duration and the patients
#   Tables S34 to S36   correct OBDC with another utility, other correlations
#                       and the combination started at the lowest dose
#   Table S38           patients above the MTDC
#   Table S42           four more scenarios (Table S41), 4 x 2 and 5 x 3 doses
#
# Tables S37, S39 and S40 (trials stopped for several reasons, trials stopped
# for toxicity and the number of open dose levels) are not compared: the
# article does not say how these events are counted over the subtrials, and
# the program does not count them.
#
# The program behind the tables is public
# (https://github.com/masahikoji/BOIN-MC). It departs from the text in some
# rules, listed in the help of sim_boin_mc(), and in these settings:
#
#   * the target of the response of the combinations is 0.60, not 0.25;
#   * a dose is excluded for its response data with a probability above 0.90;
#   * 14 patients arrive per 28 days, not one per 14 days;
#   * the numbers of patients of Tables S3 and S17 to S28 and the duration of
#     the combinations are averages over the trials that go on to them, those
#     of Tables S33 and S38 are over all trials, and Table S32 is the standard
#     deviation of the duration of the combinations, 0 in the other trials;
#   * without backfill, the duration is not simulated but computed from the
#     average numbers of patients, see takedakojima2026_formula();
#   * the MTDC of a level of drug B is the combination with the DLT probability
#     closest to 0.30 even where all are far above it, so that the combinations
#     at the lowest dose of drug A never count as overdosing (Scenario 10).
#
# The judged rows use boinmc_compatible = TRUE and these settings. The rows
# with the rules and the settings of the article, the default of the package,
# are INFO.
#
# A cell is judged PASS when it lies within
#
#   4 x SE(published - reproduced) + 0.05
#
# of the published value, where the variance of a percentage is that of a
# binomial proportion and that of an average or a standard deviation comes
# from the simulated trials, and FAIL otherwise. The cells outside this
# tolerance whose cause is known are listed in inst/validation/explained.csv
# and become EXPLAINED.
#
# Usage, from the package root (about three minutes):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_TakedaKojima2026.R")
#   res <- run_reproduce_takedakojima2026()
#   table(res$design, res$judgement)
#
# The judgements are written to
# inst/reproduce/results/reproduce_TakedaKojima2026.csv.

# The cells of the tables: inst/reproduce/takedakojima2026-tables.csv, written
# by a program from the text of the supplemental tables.
takedakojima2026_tables <- function(path = file.path(
                                      "inst", "reproduce",
                                      "takedakojima2026-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# The matrices of a scenario, with the published OBDCs, and the MTDC of every
# level of drug B as the article counts them.
takedakojima2026_scenario <- function(tab, s) {
  z <- tab[tab$table %in% c("Table 1", "Table S41") & tab$scenario == s, ]
  take <- function(quantity) {
    v <- z[z$quantity == quantity, ]
    m <- matrix(NA_real_, max(v$dose_a), max(v$dose_b) + 1L)
    m[cbind(v$dose_a, v$dose_b + 1L)] <- v$value
    m
  }
  sc <- list(p_true = take("Toxicity"), p_resp = take("Response"),
             obdc = take("OBDC") == 1)
  # Compared as computed, so that 0.20 is closer to 0.30 than 0.40 is
  # (Scenario 6), as in the published tables
  distance <- abs(sc$p_true - 0.30)
  sc$mtdc <- apply(distance, 2L, function(d) max(which(d == min(d))))
  sc$above <- row(sc$p_true) > sc$mtdc[col(sc$p_true)]
  # The best of the combinations with drug B, as in Table S31
  utility <- 100 * sc$p_resp * (1 - sc$p_true) + 60 * sc$p_resp * sc$p_true +
    40 * (1 - sc$p_resp) * (1 - sc$p_true)
  utility[sc$above] <- 0
  utility[, 1L] <- 0
  sc$obdc_comb <- utility >= max(utility) - 1e-10
  sc
}

takedakojima2026_simulate <- function(sc, backfill, n_trials, seed,
                                      compatible = TRUE, ...) {
  setting <- if (compatible) {
    list(target_resp_comb = 0.60, cutoff_eli_resp = 0.90, accrual_rate = 14)
  } else {
    list(target_resp_comb = 0.25, cutoff_eli_resp = 0.95, accrual_rate = 2)
  }
  do.call(sim_boin_mc, c(
    list(target = 0.30, target_resp = 0.25, p_true = sc$p_true,
         p_resp = sc$p_resp, n_cohort = 10, cohort_size = 3, window = 1,
         resp_window = 2, backfill = backfill, n_trials = n_trials,
         boinmc_compatible = compatible, keep_trials = TRUE, seed = seed),
    setting, list(...)
  ))
}

# Average time to the end of the assessment of the DLT, at the DLT or at the
# end of the window of 1, with half of the DLTs in the second half.
takedakojima2026_dlt_time <- function(p) {
  cdf <- function(t) {
    shape <- log(log(1 - p) / log(1 - p / 2)) / log(2)
    1 - (1 - p)^(t^shape)
  }
  1 - stats::integrate(cdf, 0, 1)$value
}

# The duration of the trials without backfill in the published tables: the
# cohorts one after the other, plus the arrival of the patients.
takedakojima2026_formula <- function(sc, n_pts) {
  time <- matrix(vapply(as.numeric(sc$p_true), takedakojima2026_dlt_time, 1),
                 nrow(sc$p_true))
  sum(time * n_pts / 3) + 2 + (sum(n_pts) - 2) * 0.5 / 2
}

# Standard deviation of the estimate of a standard deviation, times sqrt(n).
takedakojima2026_sd_of_sd <- function(x) {
  s2 <- mean((x - mean(x))^2)
  sqrt((mean((x - mean(x))^4) - s2^2) / (4 * s2))
}

takedakojima2026_rows <- function(item, design, quantity, published,
                                  reproduced, sd_trial, n_trials, judged,
                                  n_pub = 10000) {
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

takedakojima2026_sd_percent <- function(published, reproduced) {
  p <- (published + reproduced) / 200
  100 * sqrt(p * (1 - p))
}

# Tables S1 to S4, S32, S33 and S38.
takedakojima2026_summary <- function(tab, s, design, label, sc, oc, judged) {
  tr <- oc$trials
  on <- !is.na(tr$mono_obd)
  n_pts <- tr$n_pts[on, , , drop = FALSE]
  total <- rowSums(tr$n_pts)
  above <- rowSums(sweep(tr$n_pts, 2:3, sc$above, `*`))
  duration <- tr$duration - tr$duration_mono
  time <- if (oc$settings$backfill || !judged) {
    c(mean(tr$duration_mono) + mean(duration[on]), stats::sd(tr$duration))
  } else {
    n_mean <- apply(n_pts, 2:3, mean)
    c(takedakojima2026_formula(sc, n_mean), 0.55 * stats::sd(total[on]))
  }
  rec <- c(sum(oc$sel_percent[sc$obdc]), sum(oc$sel_percent[sc$above]),
           mean(total[on]), time[1L], stats::sd(duration), stats::sd(total),
           mean(above))
  table <- paste("Table", c("S1", "S2", "S3", "S4", "S32", "S33", "S38"))
  z <- tab[tab$scenario == s & tab$design == design, ]
  z <- z[match(table, z$table), ]
  sd_trial <- c(takedakojima2026_sd_percent(z$value[1:2], rec[1:2]),
                stats::sd(total[on]), time[2L],
                takedakojima2026_sd_of_sd(duration),
                takedakojima2026_sd_of_sd(total), stats::sd(above))
  use <- if (judged) seq_along(rec) else 1:4
  takedakojima2026_rows(
    paste0(table, ", Scenario ", s), label, z$quantity, z$value, rec, sd_trial,
    oc$n_trials, judged
  )[use, ]
}

# Tables S5 to S28.
takedakojima2026_cells <- function(tab, s, design, oc) {
  tr <- oc$trials
  on <- !is.na(tr$mono_obd)
  n_pts <- tr$n_pts[on, , , drop = FALSE]
  rows <- lapply(1:2, function(part) {
    z <- tab[tab$table == paste0("Table S", s + c(4L, 16L)[part]) &
               tab$design == design, ]
    cell <- cbind(z$dose_a, z$dose_b + 1L)
    rec <- if (part == 1L) oc$sel_percent else apply(n_pts, 2:3, mean)
    sd_trial <- if (part == 1L) {
      takedakojima2026_sd_percent(z$value, rec[cell])
    } else {
      apply(n_pts, 2:3, stats::sd)[cell]
    }
    takedakojima2026_rows(
      paste0(z$table, ", Scenario ", s), design,
      paste0(z$quantity, " A", z$dose_a, "B", z$dose_b), z$value, rec[cell],
      sd_trial, oc$n_trials, TRUE
    )
  })
  do.call(rbind, rows)
}

# Tables S29 to S31.
takedakojima2026_mtdc <- function(tab, s, design, sc, oc) {
  tr <- oc$trials
  on <- !is.na(tr$mono_obd)
  final <- boin_mc_select_obd(
    tr$n_pts[on, , , drop = FALSE], tr$n_tox[on, , , drop = FALSE],
    tr$n_resp[on, , , drop = FALSE], target = 0.30, target_resp = 0.25,
    target_resp_comb = 0.60, cutoff_eli_resp = 0.90, boinmc_compatible = TRUE
  )
  hit <- sweep(final$mtd_a, 2L, sc$mtdc, `==`)
  hit[is.na(hit)] <- FALSE
  # The best of the combinations up to the MTDC, ties to the highest levels
  candidate <- function(i, b) {
    top <- final$mtd_a[i, b + 1L]
    if (is.na(top)) return(rep(NA_real_, dim(final$utility)[2L]))
    u <- final$utility[i, , b + 1L]
    replace(u, seq_along(u) > top, NA_real_)
  }
  best <- vapply(seq_len(sum(on)), function(i) {
    u <- c(rep(NA_real_, dim(final$utility)[2L]), candidate(i, 1L),
           candidate(i, 2L))
    if (all(is.na(u))) 0L else max(which(u >= max(u, na.rm = TRUE)))
  }, integer(1))
  rec <- c(100 * colMeans(hit),
           100 * sum(best %in% which(sc$obdc_comb)) / oc$n_trials)
  pick <- function(table, dose_b = NA) {
    z <- tab[tab$table == table & tab$scenario == s & tab$design == design, ]
    z$value[is.na(dose_b) | z$dose_b %in% dose_b]
  }
  pub <- c(pick("Table S29"), pick("Table S30", 1), pick("Table S30", 2),
           pick("Table S31"))
  takedakojima2026_rows(
    paste0("Table ", c("S29", "S30", "S30", "S31"), ", Scenario ", s), design,
    c("Correct MTD of A alone (%)", "Correct MTDC B1 (%)",
      "Correct MTDC B2 (%)", "Correct OBD among the combinations (%)"),
    pub, rec, takedakojima2026_sd_percent(pub, rec), oc$n_trials, TRUE
  )
}

# Tables S34 to S36 and S42: the correct OBDC with one change.
takedakojima2026_change <- function(tab, table, s, design, quantity, sc, oc) {
  z <- tab[tab$table == table & tab$scenario == s & tab$design == design &
             tab$quantity == quantity, ]
  rec <- sum(oc$sel_percent[sc$obdc])
  takedakojima2026_rows(
    paste0(table, ", Scenario ", s), design, quantity, z$value, rec,
    takedakojima2026_sd_percent(z$value, rec), oc$n_trials, TRUE
  )
}

reproduce_takedakojima2026_scenario <- function(tab, s, n_trials, seed) {
  sc <- takedakojima2026_scenario(tab, s)
  rows <- lapply(c("BOIN-MC-1", "BOIN-MC-2"), function(design) {
    run <- function(...) {
      takedakojima2026_simulate(sc, design == "BOIN-MC-1", n_trials, seed, ...)
    }
    change <- function(table, quantity, ...) {
      takedakojima2026_change(tab, table, s, design, quantity, sc, run(...))
    }
    if (s > 12) return(change("Table S42", "Correct OBDC (%)"))
    oc <- run()
    correct <- "Correct OBDC (%), "
    rbind(
      takedakojima2026_summary(tab, s, design, design, sc, oc, TRUE),
      takedakojima2026_summary(tab, s, design,
                               paste(design, "(rules of the article)"), sc,
                               run(compatible = FALSE), FALSE),
      takedakojima2026_cells(tab, s, design, oc),
      takedakojima2026_mtdc(tab, s, design, sc, oc),
      change("Table S34", paste0(correct, "utility 100/75/25/0"),
             psi00 = 25, psi11 = 75),
      change("Table S35", paste0(correct, "correlation 0"), resp_cor = 0),
      change("Table S35", paste0(correct, "correlation -0.2"),
             resp_cor = -0.2),
      change("Table S36", paste0(correct, "start at the lowest dose"),
             comb_start = "lowest")
    )
  })
  do.call(rbind, rows)
}

# Judgements of FAIL listed in inst/validation/explained.csv, with the
# reason, become EXPLAINED.
takedakojima2026_apply_explained <- function(res, file,
                                             path = file.path(
                                               "inst", "validation",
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

run_reproduce_takedakojima2026 <- function(n_trials = 10000, seed = 123,
                                           out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_boin_mc", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- takedakojima2026_tables()
  res <- lapply(1:16, function(s) {
    reproduce_takedakojima2026_scenario(tab, s, n_trials, seed)
  })
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  res <- takedakojima2026_apply_explained(res, "reproduce_TakedaKojima2026.R")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_TakedaKojima2026.csv"),
                   row.names = FALSE)
  res
}
