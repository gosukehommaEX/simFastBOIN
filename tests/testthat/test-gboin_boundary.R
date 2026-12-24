test_that("gboin_boundary matches an enumeration of the grades", {
  bd <- gboin_boundary(target = 0.47 / 1.5, score = c(0, 0.5, 1, 1.5),
                       max_n = 12, extrasafe = TRUE)

  # Computed apart from the package (Python): every number of patients per
  # grade, and the posterior probabilities by numerical integration.
  expect_s3_class(bd, "gboin_boundary")
  expect_equal(bd$n, 1:12)
  expect_equal(bd$b_esc,
               c(0, 0.5, 1, 1, 1.5, 2, 2.5, 2.5, 3, 3.5, 4, 4))
  expect_equal(bd$b_deesc,
               c(1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5.5, 6, 6.5, 7))
  expect_equal(bd$b_elim,
               c(NA, NA, 3.5, 4.5, 5, 6, 6.5, 7.5, 8, 8.5, 9, 10))
  expect_equal(bd$b_stop,
               c(NA, NA, 3, 4, 4.5, 5, 6, 6.5, 7, 7.5, 8.5, 9))
})

test_that("scores that are not evenly spaced give totals that can occur", {
  bd <- gboin_boundary(target = 0.30, score = c(0, 0.2, 0.7, 1), max_n = 9)

  # From the same computation in Python
  expect_equal(bd$b_esc,
               c(0.2, 0.4, 0.7, 0.9, 1.1, 1.4, 1.6, 1.8, 2.1))
  expect_equal(bd$b_deesc,
               c(0.7, 0.9, 1.1, 1.6, 1.8, 2.2, 2.6, 2.9, 3.3))
  expect_equal(bd$b_elim,
               c(NA, NA, 2.4, 2.8, 3.3, 3.7, 4.2, 4.6, 5))
  expect_true(all(is.na(bd$b_stop)))
})

test_that("the scores 0 and 1 give the boundaries of the BOIN design", {
  for (target in c(0.20, 0.30)) {
    bd <- gboin_boundary(target, c(0, 1), 30, extrasafe = TRUE)
    ref <- boin_boundary(target, 30, extrasafe = TRUE)
    expect_equal(bd$b_esc, as.numeric(ref$b_esc))
    expect_equal(bd$b_deesc, as.numeric(ref$b_deesc))
    expect_equal(bd$b_elim, as.numeric(ref$b_elim))
    expect_equal(bd$b_stop, as.numeric(ref$b_stop))
  }
})

test_that("the unit of the scores does not matter", {
  one <- gboin_boundary(0.30, c(0, 0.5, 1), 9)
  two <- gboin_boundary(0.30, c(0, 1, 2), 9)

  expect_equal(two$b_esc, 2 * one$b_esc)
  expect_equal(two$b_deesc, 2 * one$b_deesc)
  expect_equal(two$b_elim, 2 * one$b_elim)
  expect_equal(two$limits, 2 * one$limits)
})

test_that("the boundaries are the decisions of the simulation engine", {
  # One cohort at dose 2 of 3, then one patient at the dose decided on.
  score <- c(0, 0.5, 1, 1.5)
  for (rule in c("posterior", "count")) {
    bd <- gboin_boundary(0.47 / 1.5, score, 6, elim_rule = rule)
    for (k in c(3, 6)) {
      sim <- gboin_simulate(0.47 / 1.5, matrix(0.25, 4, 3), score,
                            n_cohort = 2, cohort_size = c(k, 1),
                            n_trials = 500, start_dose = 2, n_earlystop = 30,
                            elim_rule = rule, seed = 1)
      moved <- sim$n_pts[, 2] == k
      x <- 1.5 * sim$n_tox[moved, 2]
      expect_gt(sum(moved), 100)
      expect_identical(sim$n_pts[moved, 3] > 0, x <= bd$b_esc[k])
      expect_identical(sim$n_pts[moved, 1] > 0, x >= bd$b_deesc[k])
      expect_identical(unname(sim$eliminated[moved, 2]), x >= bd$b_elim[k])
      expect_true(any(x >= bd$b_elim[k]))
    }
  }
})

test_that("gboin_boundary validates its arguments", {
  expect_error(gboin_boundary(0.30, 1, 9), "'score' must hold")
  expect_error(gboin_boundary(0.30, c(0, 0), 9), "'score' must hold")
  expect_error(gboin_boundary(0.30, c(-1, 1), 9), "'score' must hold")
  expect_error(gboin_boundary(0.30, c(0, 1), 0), "max_n")
  expect_error(gboin_boundary(1.30, c(0, 1), 9), "'target'")
  expect_error(gboin_boundary(0.30, c(0, 1), 9, elim_rule = "x"), "arg")
})
