# Columns: (no response, DLT), (no response, no DLT), (response, DLT) and
# (response, no DLT). The posterior probabilities and utilities were computed
# with scipy.
test_that("the two rules and the posterior quantities are right", {
  res <- bard_select_obd(rbind(c(1, 13, 1, 5), c(3, 9, 2, 6)))
  expect_equal(res$obd_margin, 2L)
  expect_equal(res$obd_utility, 2L)
  expect_true(res$admissible_1 && res$admissible_2)
  expect_equal(c(res$prob_toxic_1, res$prob_toxic_2), c(0.027129, 0.362712),
               tolerance = 1e-4)
  expect_equal(c(res$prob_futile_1, res$prob_futile_2), c(0.108512, 0.014414),
               tolerance = 1e-4)
  expect_equal(c(res$utility_1, res$utility_2), c(46.904762, 48.333333),
               tolerance = 1e-7)
  # 6 and 8 responses in 20 patients: non-inferior with a margin of 0.10
  wide <- bard_select_obd(rbind(c(1, 13, 1, 5), c(3, 9, 2, 6)), margin = 0.10)
  expect_equal(wide$obd_margin, 1L)
})

test_that("a difference equal to the margin selects the lower dose", {
  # x and x + 1 responses in 20 patients differ by 0.05, whatever the rounding
  pairs <- array(0L, c(16L, 2L, 4L))
  x <- 4:19
  pairs[, 1L, 4L] <- x
  pairs[, 1L, 2L] <- 20L - x
  pairs[, 2L, 4L] <- x + 1L
  pairs[, 2L, 2L] <- 19L - x
  expect_equal(bard_select_obd(pairs)$obd_margin, rep(1L, 16L))
  # In double precision some of these differences exceed 0.05
  expect_true(any((x + 1) / 20 - x / 20 > 0.05))
})

test_that("the probabilities of toxicity are made monotone", {
  # 0.932427 at the lower dose and 0.085606 at the higher: mean 0.509017
  res <- bard_select_obd(rbind(c(5, 6, 4, 5), c(2, 8, 1, 9)))
  expect_equal(c(res$prob_toxic_1, res$prob_toxic_2), rep(0.509017, 2),
               tolerance = 1e-5)
  expect_true(res$admissible_1)
  expect_equal(res$obd_utility, 2L)
})

test_that("only admissible doses are selected", {
  safe <- c(1, 13, 1, 5)
  toxic <- c(10, 2, 5, 3)
  futile <- c(1, 18, 0, 1)
  res <- bard_select_obd(rbind(safe, toxic))
  expect_equal(c(res$obd_margin, res$obd_utility), c(1L, 1L))
  expect_false(res$admissible_2)
  res <- bard_select_obd(rbind(futile, safe), cutoff_resp = 0.90)
  expect_equal(c(res$obd_margin, res$obd_utility), c(2L, 2L))
  res <- bard_select_obd(rbind(futile, toxic), cutoff_resp = 0.90)
  expect_true(is.na(res$obd_margin) && is.na(res$obd_utility))
  # One dose, and a dose without patients
  expect_equal(bard_select_obd(rbind(safe))$obd_margin, 1L)
  expect_equal(bard_select_obd(rbind(c(0, 0, 0, 0), safe))$obd_margin, 2L)
})

test_that("invalid input is rejected", {
  good <- rbind(c(1, 13, 1, 5), c(3, 9, 2, 6))
  expect_error(bard_select_obd(good + 0.5), "whole numbers")
  expect_error(bard_select_obd(1:4), "matrix for one trial")
  expect_error(bard_select_obd(rbind(good, good)), "one or two doses")
  expect_error(bard_select_obd(good[, 1:3]), "four outcomes")
  expect_error(bard_select_obd(good, margin = 1), "margin")
  expect_error(bard_select_obd(good, utility = 1:3), "utility")
  expect_error(bard_select_obd(good, prior_resp = c(0, 1)), "prior_resp")
})
