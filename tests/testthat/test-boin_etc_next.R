decide <- function(target) {
  function(counts, current) {
    boin_etc_next(target = target, target_resp = 0.60,
                  n_pts = counts$n_pts, n_tox = counts$n_tox,
                  n_resp = counts$n_resp, current = current)
  }
}

test_that("boin_etc_next takes the decisions of the simulated trials", {
  res <- next_dose_cohort_differences("BOIN-ETC", decide(0.30))
  expect_identical(res$wrong, 0L)
  expect_gte(res$seen, 20L)
  # Another target is noticed.
  other <- next_dose_cohort_differences("BOIN-ETC", decide(0.10))
  expect_gt(other$wrong, 0L)
})

test_that("boin_etc_next starts the next subtrial and returns ties", {
  n_pts <- rbind(c(3, 0, 0), c(3, 0, 0), 0)
  n_tox <- rbind(c(0, 0, 0), c(1, 0, 0), 0)
  n_resp <- rbind(c(0, 0, 0), c(2, 0, 0), 0)
  run <- function(...) {
    boin_etc_next(target = 0.30, target_resp = 0.60, n_pts = n_pts,
                  n_tox = n_tox, n_resp = n_resp, current = c(2, 1), ...)
  }
  expect_identical(run()$decision, "stay")
  n_pts[2, 1] <- 6
  n_resp[2, 1] <- 4
  x <- run()
  expect_identical(x$decision, "new subtrial")
  expect_identical(x$candidate, c(dose_a = 2L, dose_b = 1L))
  expect_identical(as.vector(x$next_dose), c(1L, 2L))
  # DLT rate between the boundaries, low response rate and a higher dose that
  # has been tried: the doses with the highest response rate tie.
  n_pts <- rbind(c(3, 0, 0), c(3, 0, 0), c(3, 0, 0))
  n_tox <- rbind(c(0, 0, 0), c(1, 0, 0), c(2, 0, 0))
  n_resp <- rbind(c(1, 0, 0), c(1, 0, 0), c(0, 0, 0))
  x <- boin_etc_next(target = 0.30, target_resp = 0.60, n_pts = n_pts,
                     n_tox = n_tox, n_resp = n_resp, current = c(2, 1),
                     n_earlystop = 9)
  expect_true(x$tie)
  expect_equal(nrow(x$next_dose), 2L)
  expect_error(run(rule4 = "other"), "arg")
  expect_error(run(cutoff_eli = 2), "cutoff_eli")
})
