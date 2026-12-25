example_next <- function(...) {
  bf_boin_et_next(target = 0.30, target_resp = 0.25,
                  patients = two_cohorts(), n_doses = 5, window = 30, ...)
}

test_that("print.dose_next shows the decision, the reason and the doses", {
  x <- example_next(time = 121)
  out <- capture.output(val <- print(x))
  expect_identical(val, x)
  expect_match(out[1], "BF-BOIN-ET design: dose for the next cohort")
  expect_true(any(grepl("^Decision: stay at dose 2", out)))
  expect_true(any(grepl("time +: 121", out)))
  row <- out[grep("^ +2 ", out)]
  expect_match(row, "3 +0 +1 +2 +0.333 +0.667 +current, next")
  # Untried doses have no rate.
  expect_match(out[grep("^ +4 ", out)], "0 +0 +0 +0 +- +- +not treated")
  out <- capture.output(print(x, digits = 1))
  expect_match(out[grep("^ +2 ", out)], "0.3 +0.7")
})

test_that("a trial that waits shows the backfill dose", {
  out <- capture.output(print(example_next(time = 100)))
  expect_true(any(grepl("^Decision: wait before treating", out)))
  expect_true(any(grepl("^Backfill: a patient who arrives now is treated at",
                        out)))
  patients <- two_cohorts()
  patients$resp_time <- NA
  none <- bf_boin_next(target = 0.30, patients = patients, time = 100,
                       n_doses = 5, window = 30)
  expect_output(print(none), "Backfill: no dose is open")
})

test_that("combinations are named and untried ones left out", {
  n_pts <- rbind(c(3, 3, 0), c(3, 0, 0), 0)
  n_tox <- rbind(c(0, 1, 0), c(0, 0, 0), 0)
  x <- comb_boin12_next(target = 0.35, target_resp = 0.25, n_pts = n_pts,
                        n_tox = n_tox, n_resp = n_tox, current = c(1, 2))
  out <- capture.output(print(x))
  expect_true(any(grepl("A1B2", out)))
  expect_false(any(grepl("A3B3", out)))
  expect_true(all(nchar(out) <= 100))
})

test_that("the width of the session is kept", {
  old <- options(width = 72)
  on.exit(options(old))
  capture.output(print(example_next(time = 121)))
  expect_identical(getOption("width"), 72L)
})
