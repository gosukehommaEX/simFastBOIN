test_that("tite_boin_et_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("TITE-BOIN-ET", next_dose_function("TITE-BOIN-ET"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  # Another target is noticed.
  other <- next_dose_differences("TITE-BOIN-ET",
                                 next_dose_function("TITE-BOIN-ET", 0.10))
  expect_gt(sum(other$wrong), 0L)
})

test_that("tite_boin_et_next counts pending patients by their follow-up", {
  args <- list(target = 0.30, target_resp = 0.60, patients = two_cohorts(),
               n_doses = 5, window = 30, resp_window = 60)
  x <- do.call(tite_boin_et_next, c(args, time = 100))
  # Dose 2 on day 100: a completed DLT assessment, a DLT and a patient after
  # 10 of 30 days; two responses and the same patient after 10 of 60 days.
  expect_equal(x$doses$ess_tox[2], 2 + 1 / 3)
  expect_equal(x$doses$ess_resp[2], 2 + 1 / 6)
  expect_equal(x$doses$tox_rate[2], 1 / (2 + 1 / 3))
  expect_equal(x$doses$resp_rate[2], 2 / (2 + 1 / 6))
  expect_identical(x$decision, "de-escalate")
  # No patient has finished both assessments on day 91.
  x <- do.call(tite_boin_et_next, c(args, time = 91))
  expect_identical(x$decision, "wait")
  expect_match(x$reason, "0 of 3 patients")
  x <- do.call(tite_boin_et_next, c(args, time = 91, min_completed_share = 0))
  expect_false(x$decision == "wait")
  expect_error(do.call(tite_boin_et_next,
                       c(args, time = 91, min_completed_share = 2)),
               "min_completed_share")
})

test_that("an assessment that ends at 'time' up to rounding has ended", {
  # 0.1 + 0.2 is larger than 0.3 in floating point.
  patients <- data.frame(dose = 1, cohort = 1, enter = 0.1, tox_time = NA,
                         resp_time = NA)
  x <- tite_boin_et_next(target = 0.30, target_resp = 0.60,
                         patients = patients, time = 0.3, n_doses = 3,
                         window = 0.2)
  expect_identical(x$doses$n_pending[1], 0L)
  expect_identical(x$decision, "escalate")
})
