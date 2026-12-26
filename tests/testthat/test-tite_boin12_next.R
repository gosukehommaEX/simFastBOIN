test_that("tite_boin12_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("TITE-BOIN12", next_dose_function("TITE-BOIN12"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  # Another target is noticed.
  other <- next_dose_differences("TITE-BOIN12",
                                 next_dose_function("TITE-BOIN12", 0.15))
  expect_gt(sum(other$wrong), 0L)
})

test_that("completed data give the desirability of the decision table", {
  patients <- two_cohorts()
  x <- tite_boin12_next(target = 0.35, target_resp = 0.25,
                        patients = patients, time = 200, n_doses = 5,
                        window = 30, resp_window = 60)
  expect_s3_class(x, "dose_next")
  tab <- boin12_decision_table(target = 0.35, target_resp = 0.25, n = 3)
  value <- function(n_tox, n_resp) {
    tab$desirability[tab$n == 3 & tab$n_tox == n_tox & tab$n_resp == n_resp]
  }
  expect_equal(x$doses$desirability[1:2], c(value(0, 1), value(1, 2)))
  expect_equal(x$doses$n_pending, rep(0L, 5))
  expect_identical(x$decision, "stay")
  # Nobody has finished both assessments ten days after the last entry.
  x <- tite_boin12_next(target = 0.35, target_resp = 0.25,
                        patients = patients, time = 91, n_doses = 5,
                        window = 30, resp_window = 60)
  expect_identical(x$decision, "wait")
  expect_length(x$next_dose, 0L)
})

test_that("tite_boin12_next stops at n_earlystop and explores", {
  patients <- data.frame(
    dose = rep(1:2, c(3, 9)), cohort = rep(1:4, each = 3),
    enter = 10 * (1:12), tox_time = NA,
    resp_time = c(rep(NA, 3), 10 * (4:12) + 1)
  )
  run <- function(...) {
    tite_boin12_next(target = 0.35, target_resp = 0.25, patients = patients,
                     time = 300, n_doses = 4, window = 30, ...)
  }
  x <- run()
  # Nine patients at dose 2 and dose 3 not tried: explored.
  expect_identical(x$next_dose, 3L)
  expect_match(x$reason, "explored")
  x <- run(n_explore = 12, n_earlystop = 9)
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "n_earlystop")
  expect_error(run(n_star = 0), "n_star")
})

test_that("the current dose is given again when no lower one is admissible", {
  # No response in 12 patients excludes dose 1, and dose 2 has 3 DLTs in 6.
  patients <- data.frame(dose = rep(1:2, c(12, 6)),
                         cohort = rep(1:6, each = 3), enter = 100 * (1:18),
                         tox_time = NA_real_, resp_time = NA_real_)
  row <- c(13, 14, 16)
  patients$tox_time[row] <- patients$enter[row] + 1
  x <- tite_boin12_next(target = 0.35, target_resp = 0.25,
                        patients = patients, time = 3000, n_doses = 4,
                        window = 30)
  expect_identical(x$decision, "stay")
  expect_identical(which(x$doses$excluded), 1L)
  expect_match(x$reason, "calls for a lower dose")
  expect_match(x$note, "No lower dose is admissible", all = FALSE)
  expect_match(x$note, "excluded for its response data (0 responses in 12",
               all = FALSE, fixed = TRUE)
})
