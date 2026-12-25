# Trials of the BOIN-MC design, 50 for each of two settings, from a Python
# program written from Takeda and Kojima (2026): setting A with the rules of
# the article, setting B with those of the authors' program. It was fed with
# R's random numbers (Validation/boin_mc/fixture.py of the development
# folder).
boin_mc_fixture <- function(setting) {
  fx <- utils::read.csv(test_path("fixtures", "boin_mc_rules.csv"),
                        stringsAsFactors = FALSE)
  fx[fx$setting == setting, , drop = FALSE]
}

# The counts of the fixture as an array, trial by level of drug A and B.
boin_mc_counts <- function(fx, prefix) {
  columns <- paste0(prefix, "_", rep(1:3, 3), rep(0:2, each = 3))
  array(unlist(fx[columns], use.names = FALSE), c(nrow(fx), 3L, 3L))
}

boin_mc_args <- function(setting = "A", ...) {
  args <- c(
    list(target = 0.30, target_resp = 0.25, cohort_size = 3, window = 1,
         resp_window = 2, n_trials = 50, keep_trials = TRUE, seed = 20261224),
    switch(
      setting,
      A = list(
        p_true = cbind(c(0.05, 0.12, 0.25), c(0.10, 0.22, 0.35),
                       c(0.20, 0.35, 0.50)),
        p_resp = cbind(c(0.10, 0.30, 0.35), c(0.25, 0.45, 0.50),
                       c(0.40, 0.50, 0.55)),
        target_resp_comb = 0.35, n_cohort = 6, accrual_rate = 3,
        n_earlystop = 9
      ),
      B = list(
        p_true = cbind(c(0.10, 0.20, 0.30), c(0.25, 0.35, 0.45),
                       c(0.40, 0.50, 0.60)),
        p_resp = cbind(c(0.20, 0.35, 0.40), c(0.30, 0.40, 0.50),
                       c(0.45, 0.50, 0.55)),
        target_resp_comb = 0.60, n_cohort = 5, accrual_rate = 14,
        accrual = "exponential", comb_start = "lowest", resp_cor = 0,
        cutoff_eli_resp = 0.90, boinmc_compatible = TRUE
      )
    )
  )
  utils::modifyList(args, list(...))
}

boin_mc_scenarios <- function() {
  list(
    "Low toxicity" = boin_mc_args("A")[c("p_true", "p_resp")],
    "High toxicity" = boin_mc_args("B")[c("p_true", "p_resp")]
  )
}

boin_mc_multi_args <- function(...) {
  args <- boin_mc_args("A", n_trials = 60, keep_trials = FALSE, ...)
  args$p_true <- args$p_resp <- NULL
  c(args, list(scenarios = boin_mc_scenarios()))
}

next_subtrial <- function(n_pts, n_tox, n_resp, ...) {
  boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
                        target_resp = 0.25, ...)
}

# Four levels of drug A, alone and with two levels of drug B: the MTD of drug
# A alone is A4 and its OBD A3.
mono_data <- function() {
  list(n_pts = cbind(B0 = c(3, 6, 12, 9), B1 = 0, B2 = 0),
       n_tox = cbind(B0 = c(0, 0, 1, 3), B1 = 0, B2 = 0),
       n_resp = cbind(B0 = c(0, 1, 6, 4), B1 = 0, B2 = 0))
}
