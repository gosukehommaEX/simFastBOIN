test_that("bf_boin_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("BF-BOIN", next_dose_function("BF-BOIN"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  expect_gte(res$seen[["backfill"]], 5L)
  # Another target is noticed.
  other <- next_dose_differences("BF-BOIN",
                                 next_dose_function("BF-BOIN", 0.15))
  expect_gt(sum(other$wrong), 0L)
})

test_that("bf_boin_next waits, backfills and decides", {
  patients <- two_cohorts()
  args <- list(target = 0.30, patients = patients, n_doses = 5, window = 30)
  x <- do.call(bf_boin_next, c(args, time = 100))
  expect_s3_class(x, "dose_next")
  expect_identical(x$decision, "wait")
  expect_length(x$next_dose, 0L)
  # A response has been observed at dose 1, which has fewer than 12 patients.
  expect_identical(x$backfill$dose, 1L)
  expect_match(x$reason, "1 of the 3 patients")
  x <- do.call(bf_boin_next, c(args, time = 121))
  expect_identical(x$decision, "stay")
  expect_identical(x$next_dose, 2L)
  expect_null(x$backfill)
  expect_equal(x$doses$tox_rate[1:2], c(0, 1 / 3))
  # Without a response no dose is open.
  patients$resp_time <- NA
  args$patients <- patients
  expect_true(is.na(do.call(bf_boin_next, c(args, time = 100))$backfill$dose))
  # At the lowest dose there is nothing to backfill.
  args$patients <- patients[1:3, ]
  x <- do.call(bf_boin_next, c(args, time = 25))
  expect_match(x$backfill$reason, "lowest")
})

test_that("bf_boin_next stops and stays on one DLT in three patients", {
  patients <- data.frame(dose = 1, cohort = 1, enter = c(0, 1, 2),
                         tox_time = c(5, 6, 7), resp_time = NA)
  x <- bf_boin_next(target = 0.25, patients = patients, time = 40,
                    n_doses = 3, window = 30)
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "lowest_dose_eliminated")
  patients$dose <- 2
  patients$tox_time <- c(5, NA, NA)
  run <- function(...) {
    bf_boin_next(target = 0.20, patients = patients, time = 40, n_doses = 3,
                 window = 30, ...)$decision
  }
  expect_identical(run(), "de-escalate")
  expect_identical(run(stay_on_1_of_3 = TRUE), "stay")
})

test_that("bf_boin_next rejects invalid data", {
  run <- function(patients, ...) {
    args <- utils::modifyList(
      list(target = 0.30, patients = patients, time = 100, n_doses = 5,
           window = 30), list(...))
    do.call(bf_boin_next, args)
  }
  good <- two_cohorts()
  expect_error(run(good[0, ]), "patients")
  expect_error(run(good[names(good) != "tox_time"]), "tox_time")
  expect_error(run(good, n_doses = 1), "levels from 1 to 1")
  expect_error(run(good, time = -1), "has entered")
  expect_error(run(good, time = NA), "time")
  expect_error(run(good, window = 0), "window")
  bad <- good
  bad$cohort <- c(1, 1, 1, 3, 3, 3)
  expect_error(run(bad), "number the cohorts")
  bad <- good
  bad$dose[2] <- 2
  expect_error(run(bad), "same dose")
  bad <- good
  bad$tox_time[4] <- 60
  expect_error(run(bad), "earlier than the entry")
  bad <- good
  bad$enter[1] <- NA
  expect_error(run(bad), "enter")
})
