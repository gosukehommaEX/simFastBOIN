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

test_that("a conflict with a backfilled dose counts below an eliminated dose", {
  run <- function(...) {
    be_boin_next(target = 0.25, patients = backfilled_conflict(...),
                 time = 130, n_doses = 5, window = 30)
  }
  for (n_tox3 in 1:3) expect_identical(run(n_tox3)$next_dose, 1L)
  x <- run(3, n_tox2 = 1)
  expect_identical(x$next_dose, 2L)
  expect_identical(which(x$doses$excluded), 3:5)
})

test_that("a high imputed rate does not de-escalate below the target rate", {
  # On day 101 the imputed rate is above lambda_d = 0.431, but 1 DLT in the 3
  # patients is a rate below the target of 0.36.
  run <- function(target) {
    be_boin_next(target = target, patients = two_cohorts(), time = 101,
                 n_doses = 5, window = 30)
  }
  x <- run(0.36)
  expect_gt(x$doses$tox_rate[2], 0.431)
  expect_identical(x$decision, "stay")
  expect_match(x$reason, "1 in 3 patients, are below the target rate")
  x <- run(0.30)
  expect_identical(x$decision, "de-escalate")
  expect_false(grepl("below the target rate", x$reason))
})
