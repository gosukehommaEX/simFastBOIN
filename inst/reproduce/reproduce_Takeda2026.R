# Reproduction of Takeda, Zhu, Yimer and Hirakawa (2026) with simFastBOIN
#
# Takeda K, Zhu J, Yimer BB, Hirakawa A. A seamless two-stage phase I/II trial
# design with backfill and joint monitoring for dose optimization.
# Pharmaceutical Statistics 2026; 25: e70092. doi:10.1002/pst.70092
#
# The article compares two versions of its design, Proposed-E (backfill =
# "equal") and Proposed-U (backfill = "utility"), with three other designs in
# 12 scenarios of five doses: DLT limit 0.30, response limit 0.25, at most 36
# patients in cohorts of 3 in the escalation, at most 12 patients at a dose in
# Stage 1, looks every six patients in Stage 2 and three patients a month. The
# window of the DLT is one month and that of the response one or two months,
# and half of the events occur in the second half of the window. The tables of
# the two versions are
#
#   Tables 1 and S4     stopping boundaries with looks at 24, ..., 48 and at
#                       18, ..., 36 patients
#   Tables 2, 3, S2, S3 main results, with response windows of one month
#                       (2, S2) and two months (3, S3)
#   Tables S5 to S8     the same with the looks at 18, ..., 36 patients
#   Tables S9 to S12    the same with a correlation of 0.2 between the DLT and
#                       the response
#   Tables S13, S14     durations of the two stages
#   Tables S15, S16     results at the end of Stage 1
#
# The results are the percentages of trials selecting the optimal dose (OD),
# or no dose when there is none (PCS), selecting it with a claim of efficacy
# (PCC) and selecting a dose above the true MTD (PTS), the average number of
# patients (N) and the average duration in months.
#
# The tables of the article are the output of get.oc.backboinet_rp2() of the
# 'bfboinet' package, run by the authors with 1000 trials. This program
# departs from the text of the article in some rules, listed in the help of
# sim_two_stage_bf_boin_et(), so that the judged rows use
# bfboinet_compatible = TRUE and the published boundaries. The rows with the
# rules of the article, the default of the package, are INFO.
#
# The article does not say how the OD is chosen at the end of Stage 1 (Tables
# S15 and S16) and the program does not give it. The rows here take the dose
# with the highest utility (ties to the lower dose) among those that pass the
# two criteria of BF-BOIN-ET (Takeda, Zhu and Hirakawa 2025): a posterior
# probability of at most 0.95 that the DLT rate is above 0.30, and of at most
# 0.90 that the response rate is below 0.25. Among the rules tried this one is
# the closest to the published values. How the efficacy is claimed at this
# point is not known either, so that PCC is INFO without a value.
#
# A cell is judged PASS when it lies within
#
#   4 x SE(published - reproduced) + 0.05
#
# of the published value, where the variance of a percentage is that of a
# binomial proportion and that of a number of patients or a duration comes
# from the simulated trials, and FAIL otherwise. A boundary must be equal. The
# cells outside this tolerance whose cause is known are listed in
# inst/validation/explained.csv and become EXPLAINED.
#
# Usage, from the package root (about two minutes):
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Takeda2026.R")
#   res <- run_reproduce_takeda2026()
#   table(res$design, res$judgement)
#
# The judgements are written to inst/reproduce/results/reproduce_Takeda2026.csv.

# The cells of the article: inst/reproduce/takeda2026-tables.csv, written by a
# program from the text of the article and of its supporting information.
takeda2026_tables <- function(path = file.path("inst", "reproduce",
                                               "takeda2026-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# The settings behind the tables, with the table of each kind of result.
takeda2026_cases <- function() {
  data.frame(
    boundary = c("Table 1", "Table 1", "Table S4", "Table S4", "Table 1",
                 "Table 1"),
    resp_window = c(1, 2, 1, 2, 1, 2),
    resp_cor = c(0, 0, 0, 0, 0.2, 0.2),
    summary = c("Table 2", "Table 3", "Table S5", "Table S6", "Table S9",
                "Table S10"),
    by_dose = c("Table S2", "Table S3", "Table S7", "Table S8", "Table S11",
                "Table S12"),
    stage_duration = c("Table S13", "Table S14", NA, NA, NA, NA),
    stage1 = c("Table S15", "Table S16", NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )
}

# The published boundaries, as a data frame with one row per look.
takeda2026_boundary <- function(tab, table) {
  z <- tab[tab$table == table, ]
  looks <- sort(unique(z$dose))
  part <- c("futility_resp", "futility_tox", "efficacy_resp", "efficacy_tox")
  value <- lapply(part, function(q) {
    v <- z[z$quantity == q, ]
    as.integer(v$value[match(looks, v$dose)])
  })
  data.frame(n = looks, stats::setNames(value, part))
}

# The scenario of Table S1, with the OD (0 when there is none): the dose with
# the highest utility among those with a DLT probability of at most 0.30 and
# a response probability of at least 0.25.
takeda2026_scenario <- function(tab, s) {
  z <- tab[tab$table == "Table S1" & tab$scenario %in% s, ]
  take <- function(quantity) {
    v <- z[z$quantity == quantity, ]
    v$value[order(v$dose)]
  }
  sc <- list(p_true = take("Toxicity"), p_resp = take("Efficacy"))
  utility <- take("Utility")
  ok <- which(sc$p_true <= 0.30 & sc$p_resp >= 0.25)
  sc$od <- if (length(ok) == 0L) 0L else ok[which.max(utility[ok])]
  sc$toxic <- sc$p_true > 0.30
  sc
}

takeda2026_simulate <- function(design, sc, boundary, case, n_trials, seed,
                                compatible) {
  sim_two_stage_bf_boin_et(
    target = 0.30, target_resp = 0.25, p_true = sc$p_true,
    p_resp = sc$p_resp, boundary = boundary, window = 1,
    resp_window = case$resp_window, accrual_rate = 3,
    resp_cor = case$resp_cor, n_trials = n_trials,
    backfill = if (design == "Proposed-E") "equal" else "utility",
    bfboinet_compatible = compatible, keep_trials = TRUE, seed = seed
  )
}

# Rates made nondecreasing by pooling adjacent violators, weighted by n.
takeda2026_isotonic <- function(rate, n) {
  size <- rep(1L, length(rate))
  k <- 1L
  while (k < length(rate)) {
    if (rate[k] > rate[k + 1L]) {
      rate[k] <- sum(rate[k + 0:1] * n[k + 0:1]) / sum(n[k + 0:1])
      n[k] <- n[k] + n[k + 1L]
      size[k] <- size[k] + size[k + 1L]
      rate <- rate[-(k + 1L)]
      n <- n[-(k + 1L)]
      size <- size[-(k + 1L)]
      k <- max(1L, k - 1L)
    } else {
      k <- k + 1L
    }
  }
  rep(rate, size)
}

# The OD at the end of Stage 1 of each trial, 0 when no dose is left.
takeda2026_stage1_od <- function(trials) {
  vapply(seq_len(nrow(trials$n_stage1)), function(i) {
    used <- which(trials$n_stage1[i, ] > 0)
    n <- trials$n_stage1[i, used]
    y_tox <- trials$n_tox_stage1[i, used]
    y_resp <- trials$n_resp_stage1[i, used]
    too_toxic <- stats::pbeta(0.30, 1 + y_tox, 1 + n - y_tox,
                              lower.tail = FALSE) > 0.95 & n >= 3
    too_weak <- stats::pbeta(0.25, 1 + y_resp, 1 + n - y_resp) > 0.90
    ok <- which(cumsum(too_toxic) == 0 & !too_weak)
    if (length(ok) == 0L) return(0L)
    pt <- takeda2026_isotonic(y_tox / n, n)
    pe <- y_resp / n
    utility <- round(100 * pe * (1 - pt) + 60 * pe * pt +
                       40 * (1 - pe) * (1 - pt), 10)
    used[ok][which.max(utility[ok])]
  }, integer(1))
}

# Judge the reproduced values, with the standard deviation of a trial. Cells
# without a number in the article are left out.
takeda2026_rows <- function(item, design, quantity, published, reproduced,
                            sd_trial, n_trials, judged, n_pub = 1000) {
  tolerance <- 4 * sd_trial * sqrt(1 / n_pub + 1 / n_trials) + 0.05
  within <- abs(published - reproduced) <= tolerance + 1e-12
  rows <- data.frame(
    item = item, design = design, quantity = quantity,
    published = published, reproduced = round(reproduced, 2),
    tolerance = round(tolerance, 2),
    judgement = if (judged) ifelse(within, "PASS", "FAIL") else "INFO",
    stringsAsFactors = FALSE
  )
  rows[!is.na(rows$published), ]
}

takeda2026_sd_percent <- function(published, reproduced) {
  p <- (published + reproduced) / 200
  100 * sqrt(p * (1 - p))
}

# PCS, PCC, PTS, the number of patients and the duration.
takeda2026_summary_rows <- function(tab, table, s, design, label, selected,
                                    claimed, n_pts, duration, sc, n_trials,
                                    judged) {
  z <- tab[tab$table == table & tab$scenario %in% s & tab$design == design, ]
  quantity <- c("PCS", "PCC", "PTS", "N", "Duration")
  pub <- z$value[match(quantity, z$quantity)]
  correct <- selected == sc$od
  # The article gives no PCC where no dose is the OD
  pcc <- if (sc$od == 0L) 0 else 100 * mean(correct & claimed)
  rec <- c(100 * mean(correct), pcc,
           100 * mean(selected %in% which(sc$toxic)), mean(n_pts),
           mean(duration))
  sd_trial <- c(takeda2026_sd_percent(pub[1:3], rec[1:3]),
                stats::sd(n_pts), stats::sd(duration))
  takeda2026_rows(paste0(table, ", Scenario ", s), label, quantity, pub, rec,
                  sd_trial, n_trials, judged)
}

takeda2026_dose_rows <- function(tab, table, s, design, oc, n_trials) {
  z <- tab[tab$table == table & tab$scenario %in% s & tab$design == design, ]
  z <- z[order(match(z$quantity, unique(z$quantity)), z$dose), ]
  rec <- c("Selection (%)" = list(oc$sel_percent),
           "Claim (%)" = list(oc$claim_percent),
           "Patients" = list(oc$n_pts_dose))
  total <- oc$trials$n_stage1 + oc$trials$n_stage2
  rows <- lapply(names(rec), function(q) {
    pub <- z$value[z$quantity == q]
    new <- unname(rec[[q]])
    sd_trial <- if (q == "Patients") {
      apply(total, 2L, stats::sd)
    } else {
      takeda2026_sd_percent(pub, new)
    }
    takeda2026_rows(paste0(table, ", Scenario ", s), design,
                    paste0(q, " DL", seq_along(pub)), pub, new, sd_trial,
                    n_trials, TRUE)
  })
  do.call(rbind, rows)
}

reproduce_takeda2026_boundary <- function(tab) {
  rows <- lapply(c("Table 1", "Table S4"), function(table) {
    pub <- takeda2026_boundary(tab, table)
    new <- two_stage_boundary(h0 = c(0.10, 0.15, 0.30, 0.45),
                              h1 = c(0.05, 0.45, 0.15, 0.35),
                              looks = pub$n, type1_error = 0.10)$boundary
    part <- names(pub)[-1L]
    a <- unlist(pub[part], use.names = FALSE)
    b <- unlist(new[part], use.names = FALSE)
    data.frame(
      item = table, design = "Boundaries",
      quantity = paste0(rep(part, each = nrow(pub)), ", n = ", pub$n),
      published = a, reproduced = b, tolerance = 0,
      judgement = ifelse(a == b, "PASS", "FAIL"), stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

reproduce_takeda2026_case <- function(tab, case, n_trials, seed) {
  boundary <- takeda2026_boundary(tab, case$boundary)
  rows <- list()
  add <- function(x) rows[[length(rows) + 1L]] <<- x
  for (s in 1:12) {
    sc <- takeda2026_scenario(tab, s)
    for (design in c("Proposed-E", "Proposed-U")) {
      for (compatible in c(TRUE, FALSE)) {
        oc <- takeda2026_simulate(design, sc, boundary, case, n_trials, seed,
                                  compatible)
        tr <- oc$trials
        obd <- ifelse(is.na(tr$obd), 0L, tr$obd)
        label <- paste0(design, if (!compatible) " (rules of the article)")
        add(takeda2026_summary_rows(
          tab, case$summary, s, design, label, obd, tr$claim,
          rowSums(tr$n_stage1 + tr$n_stage2), tr$duration, sc, n_trials,
          compatible
        ))
        if (!compatible) next
        add(takeda2026_dose_rows(tab, case$by_dose, s, design, oc, n_trials))
        if (!is.na(case$stage_duration)) {
          z <- tab[tab$table == case$stage_duration & tab$scenario %in% s &
                     tab$design == design, ]
          time <- cbind(tr$duration, tr$duration_stage1,
                        tr$duration - tr$duration_stage1)
          add(takeda2026_rows(
            paste0(case$stage_duration, ", Scenario ", s), design, z$quantity,
            z$value, colMeans(time), apply(time, 2L, stats::sd), n_trials,
            TRUE
          ))
        }
        if (!is.na(case$stage1)) {
          new <- takeda2026_summary_rows(
            tab, case$stage1, s, design, design, takeda2026_stage1_od(tr),
            NA, rowSums(tr$n_stage1), tr$duration_stage1, sc, n_trials, TRUE
          )
          pcc <- new$quantity == "PCC"
          new$reproduced[pcc] <- NA
          new$tolerance[pcc] <- NA
          new$judgement[pcc] <- "INFO"
          add(new)
        }
      }
    }
  }
  do.call(rbind, rows)
}

# Judgements of FAIL listed in inst/validation/explained.csv, with the
# reason, become EXPLAINED.
takeda2026_apply_explained <- function(res, file,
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

run_reproduce_takeda2026 <- function(n_trials = 10000, seed = 123,
                                     out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_two_stage_bf_boin_et", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- takeda2026_tables()
  cases <- takeda2026_cases()
  res <- c(
    list(reproduce_takeda2026_boundary(tab)),
    lapply(seq_len(nrow(cases)), function(k) {
      reproduce_takeda2026_case(tab, cases[k, ], n_trials, seed)
    })
  )
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  res <- takeda2026_apply_explained(res, "reproduce_Takeda2026.R")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Takeda2026.csv"),
                   row.names = FALSE)
  res
}
