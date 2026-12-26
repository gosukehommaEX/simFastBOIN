test_that("mab_boin_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("MAB-BOIN", next_dose_function("MAB-BOIN"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  expect_gte(res$seen[["backfill"]], 5L)
  # Another target is noticed.
  other <- next_dose_differences("MAB-BOIN",
                                 next_dose_function("MAB-BOIN", 0.15))
  expect_gt(sum(other$wrong), 0L)
})

test_that("mab_boin_next gives the example of Kojima and Takeda (2026)", {
  # Doses and values printed in the supplement of the article. The value of
  # dose 1 on days 341 and 391 is 2 / 7 = 0.286; the supplement prints 0.200
  # for the epsilon-greedy algorithm. Dose 3 takes a patient on day 391 with
  # 12 patients, which needs a higher 'n_earlystop'.
  days <- c(41, 101, 171, 251, 341, 391)
  expected <- list(
    epsilon_greedy = list(
      dose = c(1, 2, 2, 3, 2, 3),
      value = list(NULL, c(0.286, 0.486), c(0.286, 0.429),
                   c(0.286, 0.444, 0.554), c(0.286, 0.444),
                   c(0.286, 0.500, 0.529))
    ),
    ucb = list(
      dose = c(1, 2, 2, 3, 2, 2),
      value = list(NULL, c(0.729, 1.168), c(0.766, 0.908),
                   c(0.819, 0.895, 1.076), c(0.784, 0.866),
                   c(0.850, 0.946, 0.906))
    )
  )
  rate <- c(0, 0, 0.333, 0.188, 0.667, 0.182)
  example <- mab_boin_example()
  for (algorithm in names(expected)) {
    for (k in seq_along(days)) {
      x <- mab_boin_next(
        target = 0.30, target_resp = 0.25,
        patients = example[example$enter < days[k], ], time = days[k],
        n_doses = 6, window = 30, resp_window = 45, algorithm = algorithm,
        n_earlystop = 15
      )
      info <- paste(algorithm, days[k])
      expect_equal(x$backfill$dose, expected[[algorithm]]$dose[k], info = info)
      expect_equal(round(x$doses$tox_rate[x$current], 3), rate[k], info = info)
      value <- expected[[algorithm]]$value[[k]]
      if (!is.null(value)) {
        expect_equal(round(x$backfill$values$value, 3), value, info = info)
      }
    }
  }
})

test_that("mab_boin_next gives the doses of the cohorts of the example", {
  example <- mab_boin_example()
  first <- c(61, 131, 201, 291, 361)
  found <- vapply(first, function(day) {
    x <- mab_boin_next(
      target = 0.30, target_resp = 0.25,
      patients = example[example$enter < day, ], time = day, n_doses = 6,
      window = 30, resp_window = 45, n_earlystop = 15
    )
    x$next_dose
  }, integer(1))
  expect_identical(found, c(2L, 3L, 3L, 4L, 3L))
})

test_that("the options of mab_boin_next restrict the backfill doses", {
  example <- mab_boin_example()
  run <- function(day, ...) {
    mab_boin_next(target = 0.30, target_resp = 0.25,
                  patients = example[example$enter < day, ], time = day,
                  n_doses = 6, window = 30, resp_window = 45, ...)$backfill
  }
  # Dose 1 is the current dose on day 41, before any response.
  expect_identical(run(41)$dose, 1L)
  expect_true(is.na(run(41, safe_range = "below")$dose))
  expect_true(is.na(run(41, require_response = TRUE)$dose))
  expect_identical(run(251, safe_range = "below")$values$dose, 1:2)
  # Dose 3 has 12 patients on day 391.
  expect_identical(run(391)$values$dose, 1:2)
  expect_identical(run(391, n_earlystop = 15)$values$dose, 1:3)
})

test_that("patients who have just arrived count as untreated", {
  patients <- data.frame(dose = 1, cohort = 1, enter = 5, tox_time = NA,
                         resp_time = NA)
  x <- mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
                     time = 5, n_doses = 3, window = 30)
  expect_identical(x$decision, "wait")
  expect_equal(x$doses$tox_rate[1], 0)
  expect_identical(x$backfill$dose, 1L)
})

test_that("the trial stops at a dose without responses below a toxic one", {
  patients <- futile_below_toxic()
  run <- function() {
    mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
                  time = 2400, n_doses = 5, window = 30)
  }
  x <- run()
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "no_higher_admissible_dose")
  expect_identical(x$doses$status[3], "current, excluded")
  expect_output(print(x), "the rule calls for a higher dose, none is")
  # With responses at dose 3 the trial stays there.
  patients$resp_time[patients$dose == 3] <- patients$enter[patients$dose == 3]
  x <- run()
  expect_identical(x$decision, "stay")
  expect_match(x$note, "No higher dose is admissible", all = FALSE)
})

test_that("pending patients that count without a response are named", {
  # 11 patients at dose 1 on day 33, a DLT window of 30 days and a response
  # window of 300 days.
  patients <- data.frame(
    dose = 1, cohort = rep(c(1, NA), c(3, 8)), enter = rep(0:1, c(3, 8)),
    tox_time = NA_real_, resp_time = NA_real_
  )
  x <- mab_boin_next(target = 0.30, target_resp = 0.25, patients = patients,
                     time = 33, n_doses = 3, window = 30, resp_window = 300)
  expect_identical(x$next_dose, 2L)
  expect_true(x$doses$excluded[1])
  expect_match(x$note, "11 of them still under assessment and counted as",
               all = FALSE)
})
