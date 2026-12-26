test_that("the trials are those of an independent program", {
  for (setting in c("A", "B", "C")) {
    fx <- mab_boin_fixture(setting)
    oc <- do.call(sim_mab_boin, mab_boin_args(setting))
    count <- function(prefix) {
      unname(as.matrix(fx[paste0(prefix, "_", 1:5)]))
    }
    expect_equal(unname(oc$trials$n_pts), count("n"), info = setting)
    expect_equal(unname(oc$trials$n_bf), count("bf"), info = setting)
    expect_equal(unname(oc$trials$n_tox), count("y"), info = setting)
    expect_equal(unname(oc$trials$n_resp), count("x"), info = setting)
    expect_equal(oc$trials$obd, fx$obd, info = setting)
    expect_equal(oc$trials$stop_reason, fx$stop_reason, info = setting)
    expect_equal(oc$trials$duration, fx$duration, tolerance = 1e-6,
                 info = setting)
  }
})

test_that("sim_mab_boin returns consistent operating characteristics", {
  oc <- do.call(sim_mab_boin, mab_boin_args("A", n_trials = 300))
  expect_s3_class(oc, "mab_boin_oc")
  expect_identical(oc$design, "MAB-BOIN")
  expect_identical(oc$algorithm, "epsilon_greedy")
  expect_equal(sum(oc$sel_percent) + oc$percent_no_obd, 100)
  expect_equal(sum(oc$stop_reason_percent), 100)
  tr <- oc$trials
  expect_true(all(tr$n_bf <= tr$n_pts))
  expect_identical(rowSums(tr$n_pts) - rowSums(tr$n_bf),
                   3 * tr$cohorts_used)
  expect_equal(oc$total_n_bf, mean(rowSums(tr$n_bf)))
  expect_equal(oc$duration, mean(tr$duration))
  # Backfilling stops at 12 patients; only cohorts can go above it.
  expect_true(all(tr$n_bf <= 12))
  # The rules of the text backfill dose 1 before any response.
  expect_gt(mean(tr$n_bf[, 1]), 0)
})

test_that("the options change the backfill dose as described", {
  run <- function(...) {
    do.call(sim_mab_boin, mab_boin_args("A", n_trials = 200, ...))
  }
  none <- run(p_resp = rep(0, 5), require_response = TRUE,
              cutoff_eli_resp = 0.999999)
  expect_equal(none$total_n_bf, 0)
  expect_gt(run(p_resp = rep(0, 5), cutoff_eli_resp = 0.999999)$total_n_bf, 0)
  # Only the doses below the current one: the highest dose gets no patient.
  below <- run(safe_range = "below")
  expect_equal(unname(below$n_bf_dose[5]), 0)
  expect_gt(run(backfill_extension = 100)$total_n_bf, run()$total_n_bf)
})

test_that("Thompson sampling draws from the Beta distribution", {
  # Dose 1 with 1 response among 3 patients and dose 2 with 2 among 3, their
  # assessments completed: Pr(X2 > X1) for Beta(2, 3) and Beta(3, 2) is
  # 11 / 14 by integration.
  patients <- data.frame(
    dose = rep(1:3, each = 3), cohort = rep(1:3, each = 3),
    enter = c(0, 0, 0, 50, 50, 50, 100, 100, 100), tox_time = NA,
    resp_time = c(1, NA, NA, 51, 51, NA, NA, NA, NA)
  )
  set.seed(4)
  drawn <- replicate(4000, mab_boin_next(
    target = 0.30, target_resp = 0.25, patients = patients, time = 100,
    n_doses = 4, window = 30, algorithm = "thompson", safe_range = "below"
  )$backfill$values$value)
  p <- stats::integrate(function(x) {
    stats::dbeta(x, 2, 3) * stats::pbeta(x, 3, 2, lower.tail = FALSE)
  }, 0, 1)$value
  expect_lt(abs(mean(drawn[2, ] > drawn[1, ]) - p), 4 * sqrt(p * (1 - p) / 4000))
  expect_gt(stats::ks.test(drawn[1, ], "pbeta", 2, 3)$p.value, 0.001)
  expect_gt(stats::ks.test(drawn[2, ], "pbeta", 3, 2)$p.value, 0.001)
})

test_that("the seed reproduces the trials and the session state is kept", {
  set.seed(99)
  before <- .Random.seed
  a <- do.call(sim_mab_boin, mab_boin_args("C"))
  expect_identical(.Random.seed, before)
  b <- do.call(sim_mab_boin, mab_boin_args("C"))
  expect_identical(a$trials, b$trials)
})

test_that("verbose reports the simulation", {
  msgs <- capture_messages(
    do.call(sim_mab_boin, mab_boin_args("A", n_trials = 5, verbose = TRUE))
  )
  expect_true(any(grepl("Simulating", msgs)))
})

test_that("invalid input is rejected", {
  run <- function(...) do.call(sim_mab_boin, mab_boin_args("A", ...))
  expect_error(run(algorithm = "greedy"), "arg")
  expect_error(run(safe_range = "above"), "arg")
  expect_error(run(require_response = NA), "require_response")
  expect_error(run(backfill_extension = -1), "backfill_extension")
  expect_error(run(start_dose = 6), "start_dose")
  expect_error(run(p_resp = c(0.1, 0.2)), "p_resp")
  expect_error(run(window = 0), "window")
  expect_error(run(n_earlystop = 0), "n_earlystop")
})

test_that("the trial ends at a dose that only the responses exclude", {
  # Expected values from the independent program. The rule calls for an
  # escalation, no higher dose is admissible and the response data exclude the
  # current dose in 58 of the 300 trials.
  oc <- sim_mab_boin(
    target = 0.30, target_resp = 0.30, p_true = c(0.05, 0.10, 0.55, 0.65),
    p_resp = c(0.35, 0.12, 0.15, 0.20), n_cohort = 10, cohort_size = 3,
    window = 1, accrual_rate = 3, algorithm = "ucb", n_earlystop = 12,
    n_elimination = 3, cutoff_eli = 0.85, cutoff_eli_resp = 0.85,
    n_trials = 300, keep_trials = TRUE, seed = 1
  )
  expect_equal(unname(colSums(oc$trials$n_pts)), c(3406, 2694, 1364, 99))
  expect_equal(unname(colSums(oc$trials$n_bf)), c(2059, 747, 146, 6))
  ends <- table(oc$trials$stop_reason)
  expect_equal(ends[["no_higher_admissible_dose"]], 58)
  expect_equal(ends[["no_admissible_dose"]], 30)
  expect_equal(ends[["no_lower_admissible_dose"]], 9)
})
