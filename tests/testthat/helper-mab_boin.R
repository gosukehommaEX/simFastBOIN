# Trials of the MAB-BOIN design, 40 for each of three settings, from a Python
# program written from Kojima and Takeda (2026): setting A with the rules of
# the text, setting B with those of the published tables, setting C with
# Thompson sampling. It was fed with R's random numbers
# (Validation/mab_boin/fixture.py of the development folder).
mab_boin_fixture <- function(setting) {
  fx <- utils::read.csv(test_path("fixtures", "mab_boin_rules.csv"),
                        stringsAsFactors = FALSE)
  fx[fx$setting == setting, , drop = FALSE]
}

mab_boin_args <- function(setting = "A", ...) {
  args <- c(
    list(target = 0.30, target_resp = 0.25,
         p_true = c(0.05, 0.10, 0.15, 0.25, 0.45),
         p_resp = c(0.10, 0.30, 0.45, 0.60, 0.65), cohort_size = 3,
         window = 30, n_trials = 40, keep_trials = TRUE, seed = 20261225),
    switch(
      setting,
      A = list(n_cohort = 10, resp_window = 45, accrual_rate = 0.1),
      B = list(n_cohort = 8, resp_window = 45, accrual_rate = 0.1,
               accrual = "fixed", algorithm = "ucb", safe_range = "below",
               require_response = TRUE, backfill_extension = 100,
               n_earlystop = 9),
      C = list(n_cohort = 8, accrual_rate = 0.2, accrual = "exponential",
               algorithm = "thompson", require_response = TRUE,
               backfill_extension = 30)
    )
  )
  utils::modifyList(args, list(...))
}

# The example of the supplement of Kojima and Takeda (2026): windows of 30 and
# 45 days, every event right after the dose. Backfilled patients have no
# cohort.
mab_boin_example <- function() {
  part <- function(dose, cohort, enter, tox, resp) {
    data.frame(dose = dose, cohort = cohort, enter = enter,
               tox_time = ifelse(tox == 1, enter, NA),
               resp_time = ifelse(resp == 1, enter, NA))
  }
  rbind(
    part(1, 1, c(1, 11, 31), 0, 0),
    part(1, NA, c(41, 51), 0, c(1, 0)),
    part(2, 2, c(61, 81, 91), 0, c(0, 1, 0)),
    part(2, NA, c(101, 116), 0, c(1, 0)),
    part(3, 3, c(131, 141, 151), c(0, 0, 1), c(1, 0, 0)),
    part(2, NA, c(171, 176), 0, c(1, 0)),
    part(3, 4, c(201, 221, 241), 0, c(1, 1, 0)),
    part(3, NA, c(251, 256, 266), c(0, 1, 0), c(1, 0, 0)),
    part(4, 5, c(291, 301, 321), c(0, 1, 1), c(1, 1, 0)),
    part(2, NA, 341, 0, 1),
    part(3, 6, c(361, 371, 381), 0, c(1, 1, 0))
  )
}
