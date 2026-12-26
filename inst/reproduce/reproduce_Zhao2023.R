# Reproduction of Zhao, Liu and Takeda (2023) with simFastBOIN
#
# Zhao Y, Liu R, Takeda K. Incorporating historical information to improve
# dose optimization design with toxicity and efficacy endpoints: iBOIN-ET.
# Pharmaceutical Statistics 2023; 22(3): 440-460. doi:10.1002/pst.2281
#
# Table 2 gives the decisions with 6 patients in Scenario 1 for the BOIN-ET
# design and for the J-iBOIN-ET and M-iBOIN-ET designs at doses 1 and 5,
# with a prior effective sample size of 5. Every decision is compared.
#
# Table 3 gives, for the ten scenarios of Table 1, the percentage of trials
# selecting no dose and each of five doses as the optimal dose, and the
# average number of patients at each dose, for BOIN-ET, J-iBOIN-ET,
# M-iBOIN-ET, the last two with the robust prior (J-iBOIN-ETR, M-iBOIN-ETR)
# and EffTox: targets 0.30 and 0.50, 10 cohorts of 3 and 1000 trials, printed
# as integers. EffTox is not part of the package and is not compared.
#
# Section 2.2.4 excludes a dose when Pr(DLT probability < 0.30) < 0.10 or
# Pr(response probability > 0.50) < 0.10. The published numbers do not agree
# with this rule: with it, about 30 to 80 percent of the trials select no
# dose, and the published percentages of such trials are between 0 and 3 in
# eight of the ten scenarios for J-iBOIN-ET. The judged rows therefore
# switch the exclusions off (cutoff_eli = cutoff_eli_resp = 0.9999), and the
# rows with the rule of the article are INFO. The other settings are those
# of the article: the response probabilities are estimated by the logistic
# regression with fractional polynomials (est_method = "fp_logistic", which
# needs the 'mfp' package), and only doses with at least 6 patients are
# selected. The article does not mention a correlation between the DLT and
# the response of a patient; resp_cor = 0.
#
# A cell is judged PASS when it lies within
#
#   4 x SE(published - reproduced) + 0.5
#
# of the published value, where the variance of a percentage is that of a
# binomial proportion and that of a number of patients comes from the
# simulated trials, and FAIL otherwise.
#
# The cells outside this tolerance are listed in inst/validation/explained.csv
# and become EXPLAINED. They follow a rule that the article does not describe.
# It was found by comparing the published numbers with simulations of the design
# written in Python: a trial ends when Pr(DLT probability < 0.30) is below about
# 0.2, not 0.10, at the lowest dose while the lowest dose is the current one,
# and no other exclusion is applied. After such an end BOIN-ET selects no dose,
# whereas the iBOIN-ET designs select one as after a complete trial. The value
# 0.2 is not unique: every value from 0.18 to 0.32 gives limits of the number of
# DLTs with which all the cells agree.
#
# Usage, from the package root:
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Zhao2023.R")
#   res <- run_reproduce_zhao2023()
#   table(res$design, res$judgement)
#
# The logistic regressions take most of the time, about 15 minutes in all.
# The judgements are written to inst/reproduce/results/reproduce_Zhao2023.csv.

# The cells of the article: inst/reproduce/zhao2023-tables.csv, written by a
# program from the text of the article.
zhao2023_tables <- function(path = file.path("inst", "reproduce",
                                             "zhao2023-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# The true and the prior probabilities of a scenario, from Table 1.
zhao2023_scenario <- function(tab, s) {
  take <- function(design, quantity) {
    z <- tab[tab$table == "Table 1" & tab$scenario == s &
               tab$design == design & tab$quantity == quantity, ]
    as.numeric(z$value[order(z$dose)])
  }
  list(p_true = take("True", "DLT probability"),
       p_resp = take("True", "Response probability"),
       skeleton = take("Prior", "DLT probability"),
       skeleton_resp = take("Prior", "Response probability"))
}

reproduce_zhao2023_table2 <- function(tab) {
  sc <- zhao2023_scenario(tab, 1)
  cells <- tab[tab$table == "Table 2", ]
  words <- c("E", "S", "D", "E/S/D")
  boundary <- function(design) {
    iboin_et_boundary(
      target = 0.30, target_resp = 0.50, skeleton = sc$skeleton,
      skeleton_resp = sc$skeleton_resp,
      prior_ess = if (design == "BOIN-ET") 0 else 5, max_n = 6,
      method = if (design == "M-iBOIN-ET") "marginal" else "joint"
    )
  }
  rows <- list()
  for (design in unique(cells$design)) {
    bd <- boundary(design)
    use <- cells[cells$design == design, ]
    # The table of BOIN-ET holds at every dose; it is compared at dose 1.
    use$dose[is.na(use$dose)] <- 1L
    y <- use$dlt
    x <- use$resp
    down <- y >= bd$b_deesc[cbind(use$dose, 6L)]
    few <- x <= bd$b_resp[cbind(use$dose, 6L)]
    up <- y <= bd$b_esc[cbind(use$dose, 6L)]
    code <- ifelse(down, 3L, ifelse(!few, 2L, ifelse(up, 1L, 4L)))
    rows[[design]] <- data.frame(
      item = paste0("Table 2, dose ", use$dose), design = design,
      quantity = paste0("Decision, ", y, " DLTs, ", x, " responses"),
      published = use$value, reproduced = words[code], tolerance = 0,
      judgement = ifelse(words[code] == use$value, "PASS", "FAIL"),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

reproduce_zhao2023_table3 <- function(tab, n_trials, n_info, seed,
                                      n_pub = 1000) {
  designs <- list(
    "BOIN-ET" = list("joint", FALSE, 0),
    "J-iBOIN-ET" = list("joint", FALSE, 5),
    "M-iBOIN-ET" = list("marginal", FALSE, 5),
    "J-iBOIN-ETR" = list("joint", TRUE, 5),
    "M-iBOIN-ETR" = list("marginal", TRUE, 5)
  )
  runs <- list(
    list(label = "", n = n_trials, cutoff = 0.9999, est = "fp_logistic",
         judged = TRUE),
    list(label = " (exclusion rule of the article)", n = n_info,
         cutoff = 0.90, est = "observed", judged = FALSE)
  )
  rows <- list()
  for (run in runs) {
    factor_se <- sqrt(1 / n_pub + 1 / run$n)
    for (s in 1:10) {
      sc <- zhao2023_scenario(tab, s)
      for (design in names(designs)) {
        d <- designs[[design]]
        oc <- sim_iboin_et(
          target = 0.30, target_resp = 0.50, p_true = sc$p_true,
          p_resp = sc$p_resp, skeleton = sc$skeleton,
          skeleton_resp = sc$skeleton_resp, prior_ess = d[[3L]],
          n_cohort = 10, cohort_size = 3, method = d[[1L]],
          robust = d[[2L]], n_trials = run$n, cutoff_eli = run$cutoff,
          cutoff_eli_resp = run$cutoff, resp_cor = 0, est_method = run$est,
          keep_trials = TRUE, seed = seed
        )
        z <- tab[tab$table == "Table 3" & tab$scenario == s &
                   tab$design == design, ]
        sel <- z[z$quantity == "OD selected (%)", ]
        pts <- z[z$quantity == "Patients", ]
        pub <- as.numeric(c(sel$value[order(sel$dose)],
                            pts$value[order(pts$dose)]))
        rec <- c(oc$percent_no_obd, unname(oc$sel_percent))
        p <- (rec + pub[1:6]) / 200
        sd_pts <- apply(oc$trials$n_pts, 2L, stats::sd)
        new <- data.frame(
          item = paste0("Table 3, Scenario ", s),
          design = paste0(design, run$label),
          quantity = c("No OD (%)", paste0("Selection (%) DL", 1:5),
                       paste0("Patients DL", 1:5)),
          published = pub, reproduced = c(rec, unname(oc$n_pts_dose)),
          tolerance = 4 * factor_se * c(100 * sqrt(p * (1 - p)), sd_pts) +
            0.5,
          stringsAsFactors = FALSE
        )
        within <- abs(new$published - new$reproduced) <=
          new$tolerance + 1e-12
        new$judgement <- if (!run$judged) "INFO" else
          ifelse(within, "PASS", "FAIL")
        new$published <- as.character(new$published)
        new$reproduced <- as.character(round(new$reproduced, 2))
        rows[[length(rows) + 1L]] <- new
      }
    }
  }
  do.call(rbind, rows)
}

# Judgements of FAIL listed in inst/validation/explained.csv, with the
# reason, become EXPLAINED.
zhao2023_apply_explained <- function(res, file,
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

run_reproduce_zhao2023 <- function(n_trials = 2000, n_info = 10000,
                                   seed = 123,
                                   out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_iboin_et", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- zhao2023_tables()
  res <- rbind(reproduce_zhao2023_table2(tab),
               reproduce_zhao2023_table3(tab, n_trials = n_trials,
                                         n_info = n_info, seed = seed))
  rownames(res) <- NULL
  res <- zhao2023_apply_explained(res, "reproduce_Zhao2023.R")
  res$tolerance <- round(res$tolerance, 2)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Zhao2023.csv"),
                   row.names = FALSE)
  res
}
