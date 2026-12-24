test_that("the trials agree with an independent program", {
  for (s in c("A", "B")) {
    fx <- pkboin12_fixture("TITE-PKBOIN-12", s)
    trials <- do.call(tite_pkboin12_simulate,
                      c(pkboin12_args(s), pkboin12_timing(s)))
    expect_pkboin12_trials(trials, fx)
    expect_equal(trials$duration, fx$duration, tolerance = 1e-8)
  }
})

test_that("waiting for every outcome gives the PKBOIN-12 trials", {
  for (s in c("A", "B")) {
    args <- pkboin12_args(s, n_trials = 300)
    a <- do.call(pkboin12_simulate, args)
    b <- do.call(tite_pkboin12_simulate,
                 c(args, list(window = 30, resp_window = 60,
                              accrual_rate = 0.1, accrual = "fixed",
                              min_completed_share = 1)))
    for (nm in c("n_pts", "n_tox", "n_resp", "n_tox_resp", "pk_mean",
                 "pk_excluded", "cohorts_used", "stop_reason")) {
      expect_identical(b[[nm]], a[[nm]])
    }
  }
})

test_that("tite_pkboin12_simulate returns a well formed object", {
  trials <- do.call(tite_pkboin12_simulate,
                    c(pkboin12_args("A"), pkboin12_timing("A")))
  expect_s3_class(trials, "boin12_trials")
  expect_identical(trials$design, "TITE-PKBOIN-12")
  expect_length(trials$duration, 60L)
  expect_true(all(trials$duration > 0))
  expect_equal(trials$settings$resp_window, 60)
  expect_identical(trials$settings$pending_estimate, "conditional")
})

test_that("invalid arguments are rejected", {
  bad <- function(...) {
    args <- utils::modifyList(
      c(pkboin12_args("A", n_trials = 5), pkboin12_timing("A")), list(...)
    )
    do.call(tite_pkboin12_simulate, args)
  }
  expect_error(bad(window = 0), "window")
  expect_error(bad(min_completed_share = 2), "min_completed_share")
  expect_error(bad(pk_true = c(1, 2)), "pk_true")
  expect_error(bad(late_fraction = 1, event_time = "weibull"),
               "late_fraction")
})
