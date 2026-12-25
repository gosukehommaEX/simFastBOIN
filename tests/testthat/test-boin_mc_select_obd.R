example_counts <- function() {
  list(n_pts = matrix(c(3, 9, 6, 0, 6, 3, 0, 9, 6), nrow = 3),
       n_tox = matrix(c(0, 1, 2, 0, 1, 1, 0, 2, 3), nrow = 3),
       n_resp = matrix(c(0, 3, 2, 0, 3, 1, 0, 6, 4), nrow = 3))
}

select <- function(counts, ...) {
  do.call(boin_mc_select_obd,
          c(counts, list(target = 0.30, target_resp = 0.25), list(...)))
}

test_that("the estimates and the choice agree with a separate program", {
  # Isotonic estimates of the Python program of Validation/boin_mc
  fit <- select(example_counts())
  tox <- cbind(c(0.016129, 0.115385, 0.336066),
               c(0.336066, 0.336066, 0.338710), c(0.362637, 0.362637, 0.5))
  expect_equal(unname(fit$tox_est[1L, , ]), tox, tolerance = 1e-5)
  expect_equal(c(fit$obd_a, fit$obd_b), c(2L, 2L))
  expect_equal(unname(fit$mtd_a[1L, ]), c(3L, 2L, 2L))
  p <- fit$tox_est[1L, 2L, 3L]
  expect_equal(fit$utility[1L, 2L, 3L],
               100 * 6 / 9 * (1 - p) + 60 * 6 / 9 * p + 40 * 3 / 9 * (1 - p))
  # A combination without patients has no utility
  expect_true(all(is.na(fit$utility[1L, 1L, 2:3])))
})

test_that("the choice is that of the independent program in every trial", {
  for (setting in c("A", "B")) {
    fx <- boin_mc_fixture(setting)
    # Trials without a combination end without an OBD whatever their data
    ended <- fx$stop_reason == "no_monotherapy_obd"
    args <- list(n_pts = boin_mc_counts(fx, "n"),
                 n_tox = boin_mc_counts(fx, "y"),
                 n_resp = boin_mc_counts(fx, "x"), early_stop = ended)
    set <- boin_mc_args(setting)
    fit <- select(args, target_resp_comb = set$target_resp_comb,
                  cutoff_eli_resp = if (setting == "A") 0.95 else 0.90,
                  boinmc_compatible = setting == "B")
    expect_equal(unname(fit$obd_a), fx$obd_a)
    expect_equal(unname(fit$obd_b), fx$obd_b)
  }
})

test_that("a toxic or futile combination is not selected", {
  counts <- example_counts()
  counts$n_tox[2L, 3L] <- 8
  fit <- select(counts)
  expect_false(isTRUE(fit$obd_a == 2L && fit$obd_b == 2L))
  counts$n_resp[] <- 0
  counts$n_pts[] <- 30
  expect_true(is.na(select(counts)$obd_a))
})

test_that("invalid input is rejected", {
  counts <- example_counts()
  bad <- counts
  bad$n_tox[1L, 1L] <- 9
  expect_error(select(bad), "must not exceed the patients")
  bad <- counts
  bad$n_resp <- bad$n_resp[1:2, ]
  expect_error(select(bad), "n_resp")
  bad <- counts
  bad$n_pts[1L, 1L] <- 2.5
  expect_error(select(bad), "whole")
  expect_error(select(counts, early_stop = "no"), "early_stop")
  expect_error(select(counts, cutoff_eli = 1), "cutoff_eli")
})
