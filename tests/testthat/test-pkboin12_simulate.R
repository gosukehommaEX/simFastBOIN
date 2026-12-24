test_that("the trials agree with an independent program", {
  for (s in c("A", "B")) {
    trials <- do.call(pkboin12_simulate, pkboin12_args(s))
    expect_pkboin12_trials(trials, pkboin12_fixture("PKBOIN-12", s))
  }
})

test_that("pkboin12_simulate returns a well formed object", {
  trials <- do.call(pkboin12_simulate, pkboin12_args("B", n_trials = 200))
  expect_s3_class(trials, "boin12_trials")
  expect_identical(trials$design, "PKBOIN-12")
  expect_equal(dim(trials$pk_mean), c(200L, 5L))
  expect_identical(is.na(trials$pk_mean), trials$n_pts == 0L)
  expect_type(trials$pk_excluded, "logical")
  expect_identical(colnames(trials$pk_mean), paste0("DL", 1:5))
  expect_identical(trials$early_stop, trials$stop_reason %in%
                     c("no_admissible_dose", "low_exposure"))
  expect_true(all(rowSums(trials$n_pts) <= 36L))
  expect_equal(trials$boundary$pk_cut, (6000 + 4800) / 2)
  expect_null(trials$duration)
  # The highest dose is never excluded: the trial stops instead.
  expect_false(any(trials$pk_excluded[, 5L]))
})

test_that("the default cutoff is 0.8 times the target", {
  trials <- do.call(pkboin12_simulate, pkboin12_args("A", n_trials = 5))
  expect_equal(trials$boundary$pk_cut, 0.8 * 6000)
  expect_equal(trials$settings$pk_low, 0.6 * 6000)
})

test_that("a constant PK value gives certain decisions", {
  # With pk_cv = 0 the mean PK value of a dose is known after one patient:
  # below the target, 6 patients at the highest dose stop the trial, and at
  # or above the target no dose is ever excluded.
  args <- pkboin12_args("A", p_true = c(0.01, 0.01, 0.01),
                        p_resp = c(0.9, 0.9, 0.9), pk_cv = 0,
                        n_trials = 50)
  args$pk_true <- c(5000, 5500, 5900)
  args$start_dose <- 3
  low <- do.call(pkboin12_simulate, args)
  expect_true(all(low$stop_reason[low$n_pts[, 3L] >= 6L] == "low_exposure"))
  expect_true(any(low$stop_reason == "low_exposure"))
  args$pk_true <- c(6000, 6000, 6000)
  high <- do.call(pkboin12_simulate, args)
  expect_false(any(high$pk_excluded))
  expect_true(all(high$pk_mean[high$n_pts > 0L] == 6000))
})

test_that("the DLT and response rates of a dose do not depend on pk_effect", {
  # E(DLT) = p (1 + effect (E(r) - m) / m), and the truncation at 0 leaves
  # the mean of a normal variable with cv 0.25 at m within 0.01 percent, so
  # that the rates do not depend on pk_effect.
  for (effect in c(0, 1)) {
    trials <- do.call(pkboin12_simulate, pkboin12_args(
      "A", n_trials = 4000, pk_effect = effect, n_cohort = 1,
      cohort_size = 5
    ))
    expect_equal(mean(trials$n_tox[, 1L]) / 5, 0.05, tolerance = 0.1)
    expect_equal(mean(trials$n_resp[, 1L]) / 5, 0.20, tolerance = 0.05)
  }
})

test_that("the seed makes the trials reproducible", {
  a <- do.call(pkboin12_simulate, pkboin12_args("B"))
  b <- do.call(pkboin12_simulate, pkboin12_args("B"))
  expect_identical(a, b)
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  do.call(pkboin12_simulate, pkboin12_args("B", n_trials = 5))
  expect_identical(stats::runif(1), before)
})

test_that("invalid arguments are rejected", {
  bad <- function(...) {
    do.call(pkboin12_simulate, pkboin12_args("A", n_trials = 5, ...))
  }
  expect_error(bad(pk_true = c(1, 2)), "pk_true")
  expect_error(bad(pk_true = c(1, 3, 2, 4, 5)), "pk_true")
  expect_error(bad(pk_true = c(0, 1, 2, 3, 4)), "pk_true")
  expect_error(bad(pk_target = -1), "pk_target")
  expect_error(bad(pk_low = 7000), "pk_low")
  expect_error(bad(pk_cv = -0.1), "pk_cv")
  expect_error(bad(pk_effect = NA_real_), "pk_effect")
  expect_error(bad(n_eli_pk = 1), "n_eli_pk")
  expect_error(bad(cutoff_eli_pk = 1.2), "cutoff_eli_pk")
  expect_error(bad(start_dose = 6), "start_dose")
  expect_error(bad(p_resp = c(0.1, 0.2)), "p_resp")
})
