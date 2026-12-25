# Trials of the BARD design, 60 for each of two settings, from a Python
# program written from Zhao et al. (2025): setting A is the design of the
# article, setting B has no backfill, simple randomization and correlated
# outcomes. It was fed with the random numbers of the package
# (Validation/bard/fixture.py of the development folder).
bard_fixture <- function(setting) {
  fx <- utils::read.csv(test_path("fixtures", "bard_rules.csv"),
                        stringsAsFactors = FALSE)
  fx[fx$setting == setting, , drop = FALSE]
}

bard_columns <- function(fx, prefix, n) {
  unname(as.matrix(fx[, paste0(prefix, seq_len(n))]))
}

bard_args <- function(setting = "A", ...) {
  args <- c(
    list(target = 0.25, cohort_size = 3, window = 1, accrual_rate = 3,
         n_earlystop = 9, stay_on_1_of_3 = TRUE, n_trials = 60,
         keep_trials = TRUE, seed = 20261224),
    switch(
      setting,
      A = list(p_true = c(0.04, 0.12, 0.25, 0.43),
               p_resp = c(0.152, 0.181, 0.349, 0.439), n_cohort = 10,
               accrual = "uniform", no_slot = "leave"),
      B = list(p_true = c(0.15, 0.25, 0.35, 0.50),
               p_resp = c(0.30, 0.45, 0.40, 0.35), n_cohort = 6,
               resp_window = 2, n2 = 30, covariate_effects = c(1, -0.5),
               covariate_prob = c(0.3, 0.6),
               covariate_balanced = c(TRUE, TRUE), randomization = "simple",
               backfill = FALSE, margin = 0.10, resp_cor = 0.3)
    )
  )
  utils::modifyList(args, list(...))
}
