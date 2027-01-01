# Reproduction of Liu and Yuan (2015) with simFastBOIN
#
# Liu S, Yuan Y. Bayesian optimal interval designs for phase I clinical trials.
# Journal of the Royal Statistical Society: Series C 2015; 64: 507-523.
# doi:10.1111/rssc.12089
#
# The rows "Local BOIN" of Table 3 are compared within Monte Carlo error: the
# averages over 10,000 random dose-toxicity scenarios with one trial each. The
# local BOIN design is the BOIN design of this package.
#
# The settings of Section 3 are used: six doses, a target of 0.25 and 12
# cohorts of 3 patients, starting at the lowest dose. The average sample size
# of about 35 of the 36 patients shows that the trials do not stop for the
# number of patients at a dose, so that n_earlystop is above 36.
#
# The scenarios come from random_tox_scenarios() with method = "probit". The
# article sets sigma0 = 0.05 and sigma1 = sigma2 = 0.35 and "controlled the
# average probability difference around the target to be 0.07, 0.1 and 0.15 by
# varying the values of mu1 and mu2", but does not give these values. Here the
# doses below and above the MTD both have this average difference from it. The
# cells for 0.07 and 0.10 are reproduced. For 0.15 the percentage of patients
# at the MTD and the risk of poor allocation differ by two to three points;
# other values of mu1 and mu2 with the same average difference change the cells
# by as much, and none of those tried reproduces all six cells for 0.15.
#
# The risk of poor allocation is the percentage of trials with fewer than n / 6
# patients at the MTD, and the risk of high toxicity the percentage of trials
# with more than 0.25 n DLTs. The article does not say whether n is the number
# of patients treated or the planned 36. The toxicity rate and the risk of high
# toxicity agree with the article for n = 36 and not for the patients treated,
# and the percentage of patients at the MTD the other way round, so that these
# numbers are used. The risk of poor allocation is almost the same for both.
#
# The article rounds to one decimal, so a cell is judged PASS when it lies
# within four standard errors (of the difference between two independent
# simulations) plus 0.05 for the rounding, and FAIL otherwise.
#
# The published values, extracted from the text of the article, are in
# liu2015-table3.csv.
#
# Usage, from the package root:
#
#   devtools::load_all()
#   source("inst/reproduce/reproduce_Liu2015.R")
#   res <- run_reproduce_liu2015()
#
# The judgements are written to inst/reproduce/results/reproduce_Liu2015.csv.

liu2015_table3 <- function() {
  file <- "liu2015-table3.csv"
  path <- system.file("reproduce", file, package = "simFastBOIN")
  if (!nzchar(path)) path <- file.path("inst/reproduce", file)
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# The six quantities of one row of the table, one trial per row.
liu2015_trials <- function(mean_step, n_scenarios, seed) {
  scenarios <- random_tox_scenarios(
    n_scenarios = n_scenarios, n_doses = 6, target = 0.25, method = "probit",
    balanced = FALSE, mean_step = mean_step, seed = seed
  )
  x <- sim_random_scenarios(
    sim_boin, scenarios, target = 0.25, n_cohort = 12, cohort_size = 3,
    n_earlystop = 37, keep_trials = TRUE, seed = seed
  )$trials
  n <- rowSums(x$n_pts)
  n_mtd <- x$n_pts[cbind(seq_len(n_scenarios), scenarios$mtd)]
  n_tox <- rowSums(x$n_tox)
  cbind(
    "Selection of the MTD (%)" =
      100 * (!is.na(x$selected) & x$selected == scenarios$mtd),
    "Patients at the MTD (%)" = 100 * n_mtd / n,
    "Average toxicity rate (%)" = 100 * n_tox / 36,
    "Risk of poor allocation (%)" = 100 * (n_mtd < n / 6),
    "Risk of high toxicity (%)" = 100 * (n_tox > 0.25 * 36),
    "Sample size" = n
  )
}

run_reproduce_liu2015 <- function(n_scenarios = 100000, seed = 123,
                                  out_dir = "inst/reproduce/results") {
  # The functions of the package under development must be loaded.
  if (!exists("sim_random_scenarios", mode = "function")) {
    stop("run devtools::load_all() from the package root first", call. = FALSE)
  }
  tab <- liu2015_table3()
  res <- lapply(split(tab, factor(tab$mean_step, unique(tab$mean_step))),
                function(z) {
    each <- liu2015_trials(z$mean_step[1L], n_scenarios, seed)
    reproduced <- unname(colMeans(each)[z$quantity])
    se <- unname(apply(each, 2, stats::sd)[z$quantity]) *
      sqrt(1 / n_scenarios + 1 / 10000)
    tolerance <- 4 * se + 0.05
    data.frame(
      item = "Table 3, local BOIN", mean_step = z$mean_step,
      quantity = z$quantity, published = z$published,
      reproduced = round(reproduced, 2), tolerance = round(tolerance, 2),
      judgement = ifelse(abs(z$published - reproduced) <= tolerance + 1e-12,
                         "PASS", "FAIL"), stringsAsFactors = FALSE
    )
  })
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, file.path(out_dir, "reproduce_Liu2015.csv"),
                   row.names = FALSE)
  res
}
