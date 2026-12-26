# Reproduction of Chen, Zhou, Nakajima and He (2026) with simFastBOIN
#
# Chen Y, Zhou H, Nakajima K, He P. BOIN designs for dose escalation with
# selected dose combinations in oncology phase I trials. 2026.
# arXiv:2605.04212 (version 1)
#
# The article simulates BOIN-CS, BOIN-CE and BOIN-CB in the 14 scenarios of
# its Table 2 (4 x 4 combinations) with a target DLT probability of 0.30, up
# to 15 cohorts of 3, the end of the trial at 9 patients at a combination and
# 1000 trials. Supplementary Table S1 gives the percentages of trials
# selecting the true MTD ("correct"), a combination with a true DLT
# probability between 0.16 and 0.33 ("acceptable") and one above 0.33
# ("overly toxic"), and Table S2 the average numbers of patients at overly
# toxic combinations, of DLTs and of patients. Both tables have a block for
# the selected set of eight combinations and one for the full matrix, where
# BOIN-CS is the design of Lin and Yin (2017), called BOIN-C.
#
# BOIN-CB breaks ties with a Bayesian logistic regression model fitted by
# MCMC. It is not part of the package, and its cells are not compared.
#
# The authors' program ('BOIN.CX' on GitHub) with seed 123 returns every
# printed value of BOIN-C, BOIN-CS and BOIN-CE, so the published numbers are
# those of that program. It differs from the article in two points. The first
# is the use of eliminated combinations: when the set or the edge of the matrix
# leaves a single combination for an escalation, the program goes there even if
# it has been eliminated, and between two eliminated ones it takes the one with
# more patients, or one at random when they have the same number. The second is
# a de-escalation of BOIN-CE between two combinations without patients, for
# which the program always lowers drug A, whereas the article chooses at random.
# This package never gives an eliminated combination and breaks this tie at
# random, as the article describes, and it uses the random numbers in another
# order. The cells are therefore compared within simulation error:
#
#   tolerance = 4 x SE(published - reproduced) + half of the last digit,
#
# where the variance of a percentage is that of a binomial proportion and
# that of an average comes from the simulated trials.
#
# The cells outside this tolerance are listed in inst/validation/explained.csv
# with the reason and become EXPLAINED: the rules were written again in
# Python with the use of eliminated combinations of the authors' program, and
# then these cells agree as well.
#
# In Scenario 14 every combination is overly toxic. The article counts the
# correct selections as 0, whereas the combination closest to the target is
# the lowest one here; these cells are INFO.
#
# Usage, from the package root:
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Chen2026.R")
#   res <- run_reproduce_chen2026()
#   table(res$design, res$judgement)
#
# The judgements are written to inst/reproduce/results/reproduce_Chen2026.csv.

# The cells of the article: inst/reproduce/chen2026-tables.csv, written from
# the text of the article and of its supplementary material.
chen2026_tables <- function(path = file.path("inst", "reproduce",
                                             "chen2026-tables.csv")) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# The selected set of the simulations.
chen2026_set <- function() {
  matrix(c(TRUE,  TRUE,  FALSE, FALSE,
           FALSE, TRUE,  TRUE,  FALSE,
           FALSE, FALSE, TRUE,  TRUE,
           FALSE, FALSE, TRUE,  TRUE), nrow = 4, byrow = TRUE)
}

# The six quantities of a scenario and their Monte Carlo variances per trial.
chen2026_quantities <- function(oc) {
  p_true <- oc$p_true
  sel <- oc$sel_percent
  acceptable <- p_true >= 0.16 - 1e-9 & p_true <= 0.33 + 1e-9
  toxic <- p_true > 0.33 + 1e-9
  pct <- c(oc$pct_true_mtd_selected, sum(sel[acceptable]), sum(sel[toxic]))
  trials <- oc$trials
  n_trials <- dim(trials$n_pts)[1L]
  n_pts <- matrix(trials$n_pts, n_trials)
  n_toxic <- rowSums(n_pts[, which(toxic), drop = FALSE])
  n_dlt <- rowSums(matrix(trials$n_tox, n_trials))
  n_total <- rowSums(n_pts)
  data.frame(
    quantity = c("Correct selection (%)", "Acceptable selection (%)",
                 "Overly toxic selection (%)",
                 "Patients at overly toxic combinations", "DLTs",
                 "Patients"),
    reproduced = c(pct, mean(n_toxic), mean(n_dlt), mean(n_total)),
    variance = c(pct * (100 - pct), stats::var(n_toxic), stats::var(n_dlt),
                 stats::var(n_total)),
    stringsAsFactors = FALSE
  )
}

# Judgements of FAIL listed in inst/validation/explained.csv, with the
# reason, become EXPLAINED.
chen2026_apply_explained <- function(res, file,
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

run_reproduce_chen2026 <- function(n_trials = 10000, seed = 123,
                                   out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_comb_boin", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  pub <- chen2026_tables()
  truth <- pub[pub$table == "Table 2", , drop = FALSE]
  cells <- pub[pub$table != "Table 2" & pub$design != "BOIN-CB", ,
               drop = FALSE]
  runs <- unique(cells[c("scenario", "set", "design")])

  rows <- lapply(seq_len(nrow(runs)), function(i) {
    run <- runs[i, ]
    at <- truth[truth$scenario == run$scenario, , drop = FALSE]
    p_true <- matrix(NA_real_, 4L, 4L)
    p_true[cbind(at$dose_a, at$dose_b)] <- at$published
    oc <- sim_comb_boin(
      target = 0.30, p_true = p_true, n_cohort = 15, cohort_size = 3,
      n_trials = n_trials, n_earlystop = 9,
      dose_set = if (run$set == "selected") chen2026_set() else NULL,
      explore_deescalation = run$design == "BOIN-CE",
      keep_trials = TRUE, seed = seed
    )
    got <- chen2026_quantities(oc)
    ours <- merge(cells[cells$scenario == run$scenario & cells$set == run$set &
                          cells$design == run$design, , drop = FALSE],
                  got, by = "quantity", sort = FALSE)
    se <- sqrt(ours$variance / 1000 + ours$variance / n_trials)
    data.frame(
      item = paste0("Table ", ours$table, ", Scenario ", ours$scenario, ", ",
                    ours$set, " set"),
      design = ours$design, quantity = ours$quantity,
      published = ours$published, reproduced = round(ours$reproduced, 2),
      tolerance = round(4 * se + 0.05, 2), stringsAsFactors = FALSE
    )
  })
  res <- do.call(rbind, rows)
  rownames(res) <- NULL
  equal <- abs(res$published - res$reproduced) <= res$tolerance + 1e-9
  res$judgement <- ifelse(equal, "PASS", "FAIL")
  no_mtd <- grepl("Scenario 14,", res$item, fixed = TRUE) &
    res$quantity == "Correct selection (%)"
  res$judgement[no_mtd] <- "INFO"
  res <- chen2026_apply_explained(res, "reproduce_Chen2026.R")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Chen2026.csv"),
                   row.names = FALSE)
  res
}
