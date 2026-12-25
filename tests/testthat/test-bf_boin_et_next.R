test_that("bf_boin_et_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("BF-BOIN-ET", next_dose_function("BF-BOIN-ET"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  expect_gte(res$seen[["backfill"]], 5L)
  # Another target is noticed.
  other <- next_dose_differences("BF-BOIN-ET",
                                 next_dose_function("BF-BOIN-ET", 0.15))
  expect_gt(sum(other$wrong), 0L)
})

test_that("bf_boin_et_next gives the data, the decision and the reason", {
  args <- list(target = 0.30, target_resp = 0.25, patients = two_cohorts(),
               n_doses = 5, window = 30)
  x <- do.call(bf_boin_et_next, c(args, time = 100))
  expect_s3_class(x, "dose_next")
  expect_identical(x$decision, "wait")
  expect_identical(x$current, 2L)
  expect_identical(x$backfill$dose, 1L)
  # Responses at days 95 and 100, one pending patient after 10 of 30 days.
  expect_equal(x$doses$resp_rate[2], 2 / (2 + 10 / 30))
  # Dose 1: no DLT and one response in three patients, utility
  # 40 * 2 / 3 + 100 / 3.
  expect_equal(x$backfill$values$value, 60)
  x <- do.call(bf_boin_et_next, c(args, time = 121))
  expect_identical(x$decision, "stay")
  expect_identical(x$next_dose, 2L)
  expect_true(is.na(x$stop_reason))
  expect_identical(x$doses$status[1:3],
                   c("treated", "current, next", "not treated"))
})

test_that("bf_boin_et_next stops and moves away from excluded doses", {
  n <- 6
  patients <- data.frame(dose = 1, cohort = rep(1:2, each = 3),
                         enter = seq_len(n), tox_time = seq_len(n),
                         resp_time = NA)
  x <- bf_boin_et_next(target = 0.30, target_resp = 0.25, patients = patients,
                       time = 50, n_doses = 3, window = 30)
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "no_admissible_dose")
  expect_length(x$next_dose, 0L)
  expect_true(x$doses$excluded[1])
})
