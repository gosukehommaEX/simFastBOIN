# Trials of PKBOIN-12 and TITE-PKBOIN-12 computed with a Python program
# written from Sun and Tu (2025) and fed with R's random numbers
# (Validation/pkboin12/fixture.py of the development folder), for the two
# settings of pkboin12_args().
pkboin12_fixture <- function(design, scenario) {
  fx <- utils::read.csv(test_path("fixtures", "pkboin12_rules.csv"),
                        stringsAsFactors = FALSE)
  fx[fx$design == design & fx$scenario == scenario, , drop = FALSE]
}

pkboin12_columns <- function(fx, prefix) {
  unname(as.matrix(fx[, paste0(prefix, 1:5)]))
}

pkboin12_args <- function(scenario = "A", ...) {
  args <- list(target = 0.35, target_resp = 0.25, pk_target = 6000,
               n_trials = 60, seed = 20261224)
  args <- c(args, switch(
    scenario,
    A = list(p_true = c(0.05, 0.15, 0.20, 0.30, 0.45),
             p_resp = c(0.20, 0.45, 0.50, 0.55, 0.55),
             pk_true = c(2500, 5000, 6000, 7000, 8000), n_cohort = 12,
             cohort_size = 3),
    B = list(p_true = c(0.10, 0.12, 0.15, 0.20, 0.25),
             p_resp = c(0.25, 0.30, 0.30, 0.35, 0.40),
             pk_true = c(1500, 2500, 3500, 4500, 5000), n_cohort = 18,
             cohort_size = 2, start_dose = 2, tie_break = "random",
             n_earlystop = 14, resp_cor = 0.3, pk_effect = 0.5,
             pk_low = 4800, n_star = 5)
  ))
  utils::modifyList(args, list(...))
}

pkboin12_timing <- function(scenario = "A") {
  common <- list(window = 30, resp_window = 60, accrual_rate = 0.1)
  c(common, switch(
    scenario,
    A = list(event_time = "uniform"),
    B = list(accrual = "exponential", late_fraction = 0.6,
             resp_late_fraction = 0.3, min_completed_share = 0.6,
             pending_estimate = "marginal")
  ))
}

expect_pkboin12_trials <- function(trials, fx) {
  expect_equal(unname(trials$n_pts), pkboin12_columns(fx, "n"))
  expect_equal(unname(trials$n_tox), pkboin12_columns(fx, "y"))
  expect_equal(unname(trials$n_resp), pkboin12_columns(fx, "x"))
  expect_equal(unname(trials$n_tox_resp), pkboin12_columns(fx, "z"))
  expect_equal(unname(trials$pk_mean), pkboin12_columns(fx, "r"),
               tolerance = 1e-8)
  expect_equal(unname(trials$pk_excluded), pkboin12_columns(fx, "out") == 1)
  expect_equal(trials$cohorts_used, fx$cohorts)
  expect_equal(trials$stop_reason, fx$stop)
}
