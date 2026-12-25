test_that("be_boin_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("BE-BOIN", next_dose_function("BE-BOIN"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  expect_gte(res$seen[["backfill"]], 5L)
  # Another target is noticed.
  other <- next_dose_differences("BE-BOIN",
                                 next_dose_function("BE-BOIN", 0.15))
  expect_gt(sum(other$wrong), 0L)
})

test_that("be_boin_next can decide while patients are pending", {
  patients <- two_cohorts()
  # Two of three patients pending: more than the share of 0.49.
  x <- be_boin_next(target = 0.30, patients = patients, time = 95,
                    n_doses = 5, window = 30)
  expect_identical(x$decision, "wait")
  expect_match(x$reason, "max_pending_ratio")
  # One pending patient who has been followed for 11 of 30 days: with an
  # interim estimate of the DLT probability of 1/3 the imputed rate is
  # (1 + the expected value of the pending outcome) / 3.
  x <- be_boin_next(target = 0.30, patients = patients, time = 101,
                    n_doses = 5, window = 30)
  expect_identical(x$doses$n_pending[2], 1L)
  expect_false(x$decision == "wait")
  expect_gt(x$doses$tox_rate[2], 1 / 3)
})
