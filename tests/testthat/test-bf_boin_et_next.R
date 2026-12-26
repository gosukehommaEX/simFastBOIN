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

test_that("the trial stays at a dose without responses below a toxic one", {
  x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
                       patients = futile_below_toxic(), time = 2400,
                       n_doses = 5, window = 30, p_saf_resp = 0.2499)
  expect_identical(x$decision, "stay")
  expect_identical(x$next_dose, 3L)
  expect_identical(x$doses$status[3], "current, excluded, next")
  expect_identical(which(x$doses$excluded), 3:5)
  expect_match(x$note, "although it is excluded itself", all = FALSE)
  expect_match(x$note, "Dose 4 is excluded for its DLT data (5 DLTs in 6",
               all = FALSE, fixed = TRUE)
  expect_match(x$note, "Dose 3 is excluded for its response data (0 responses",
               all = FALSE, fixed = TRUE)
})

test_that("DLTs that will exclude a backfilled dose are named", {
  # 4 DLTs in the 6 patients at dose 1 on day 50; the cohort at dose 2 is
  # assessed until day 72, and the exclusions are made then.
  patients <- data.frame(
    dose = c(1, 1, 1, 2, 2, 2, 1, 1, 1),
    cohort = c(1, 1, 1, 2, 2, 2, NA, NA, NA), enter = c(0:2, 40:45),
    tox_time = c(5, rep(NA, 5), 46:48), resp_time = c(3, rep(NA, 8))
  )
  run <- function(time) {
    bf_boin_et_next(target = 0.30, target_resp = 0.25, patients = patients,
                    time = time, n_doses = 5, window = 30)
  }
  x <- run(50)
  expect_identical(x$decision, "wait")
  expect_false(any(x$doses$excluded))
  expect_match(x$note, "4 DLTs in 6 patients at dose 1, would exclude",
               all = FALSE)
  expect_match(x$note, "which would end the trial", all = FALSE)
  x <- run(72)
  expect_identical(x$stop_reason, "no_admissible_dose")
  expect_false(any(grepl("would exclude", x$note)))
  # One DLT less is not enough: P(rate > 0.30) is 0.874 for 3 in 6.
  patients$tox_time[9] <- NA
  expect_false(any(grepl("would exclude", run(50)$note)))
})
