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

test_that("a conflict with a backfilled dose counts below an eliminated dose", {
  # Dose 2 has 3 DLTs in 6 patients. Pooled with dose 3 the rate is 4 / 9 or
  # more, above lambda_d = 0.298, so the trial goes below dose 2 whatever the
  # number of DLTs at dose 3 is, also when 3 of 3 eliminate it.
  run <- function(...) {
    bf_boin_next(target = 0.25, patients = backfilled_conflict(...),
                 time = 130, n_doses = 5, window = 30)
  }
  for (n_tox3 in 1:3) {
    x <- run(n_tox3)
    expect_identical(x$next_dose, 1L)
    expect_match(x$note, "pooled with the backfilled doses lead to dose 1",
                 all = FALSE)
  }
  expect_identical(which(x$doses$excluded), 3:5)
  expect_match(x$reason, "Dose 3 is eliminated (3 DLTs in 3 patients)",
               fixed = TRUE)
  # Without the conflict the highest dose that is left is next.
  x <- run(3, n_tox2 = 1)
  expect_identical(x$next_dose, 2L)
  expect_length(x$note, 0L)
})

test_that("a backfilled dose is eliminated while the last cohort is assessed", {
  patients <- backfilled_conflict(0)[1:11, ]
  patients$tox_time <- c(rep(NA, 3), 70, 71, NA, rep(NA, 3), 86, 87)
  run <- function(time) {
    bf_boin_next(target = 0.25, patients = patients, time = time,
                 n_doses = 5, window = 30)
  }
  # P(rate > 0.25) for the patients assessed at dose 2 is 0.949 on day 85, 2
  # DLTs in 3, and 0.984 on day 86, 3 in 4; the cutoff is 0.95.
  expect_false(any(run(85)$doses$excluded))
  x <- run(86)
  expect_identical(x$decision, "wait")
  expect_identical(which(x$doses$excluded), 2:5)
  expect_match(x$note, "Dose 2 is eliminated (3 DLTs in 4 patients)",
               all = FALSE, fixed = TRUE)
  # Dose 1 has no response, so no dose is open.
  expect_true(is.na(x$backfill$dose))
  # The cohort at dose 3 ends without a DLT, but dose 3 stays eliminated.
  x <- run(115)
  expect_identical(x$next_dose, 1L)
  expect_identical(x$doses$status[2:3], c("excluded", "current, excluded"))
  # The lowest dose stops the trial without waiting for the cohort.
  patients <- data.frame(
    dose = c(1, 1, 1, 2, 2, 2, 1, 1), cohort = c(1, 1, 1, 2, 2, 2, NA, NA),
    enter = c(0:2, 40:44), tox_time = c(5, rep(NA, 5), 45, 46),
    resp_time = c(3, rep(NA, 7))
  )
  x <- run(47)
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "lowest_dose_eliminated")
  expect_true(is.null(x$backfill))
})

test_that("data without an effect on the decision are named", {
  patients <- two_cohorts()
  patients$tox_time[1] <- 40
  patients$resp_time[3] <- 55
  x <- bf_boin_next(target = 0.30, patients = patients, time = 85,
                    n_doses = 5, window = 30)
  # Patient 6 enters on day 90, the responses of patients 4 and 5 are seen
  # after day 85, and the windows end 30 days after the entry.
  expect_match(x$note, paste0(
    "Not counted: 1 patient who entered after 'time', 1 DLT after the end of ",
    "the DLT window, 1 response after the end of the response window, 2 ",
    "responses after 'time'."
  ), all = FALSE, fixed = TRUE)
  x <- bf_boin_next(target = 0.30, patients = two_cohorts(), time = 121,
                    n_doses = 5, window = 30)
  expect_length(x$note, 0L)
  patients$tox_time <- as.character(patients$tox_time)
  expect_error(bf_boin_next(target = 0.30, patients = patients, time = 85,
                            n_doses = 5, window = 30),
               "'tox_time' of 'patients' must hold numbers")
})
