decide <- function(target) {
  function(counts, current) {
    waterfall_next(target = target, n_pts = counts$n_pts,
                   n_tox = counts$n_tox, current = current,
                   cohort_size = 3)
  }
}

test_that("waterfall_next takes the decisions of the simulated trials", {
  res <- next_dose_cohort_differences("Waterfall", decide(0.30))
  expect_identical(res$wrong, 0L)
  expect_gte(res$seen, 20L)
  # Another target is noticed.
  other <- next_dose_cohort_differences("Waterfall", decide(0.15))
  expect_gt(other$wrong, 0L)
})

test_that("waterfall_next starts the next subtrial", {
  n_pts <- rbind(c(3, 0, 0, 0), c(3, 0, 0, 0), c(9, 6, 0, 0))
  n_tox <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 0), c(2, 3, 0, 0))
  run <- function(...) {
    waterfall_next(target = 0.30, n_pts = n_pts, n_tox = n_tox,
                   current = c(3, 2), cohort_size = 3, ...)
  }
  x <- run()
  expect_identical(x$decision, "de-escalate")
  expect_identical(as.vector(x$next_dose), c(3L, 1L))
  expect_null(x$candidate)
  # With twelve patients at A3B1 the first subtrial ends with it, and the
  # next one starts in the row below, one column to the right.
  n_pts[3, 1] <- 12
  n_tox[3, 1] <- 3
  x <- run()
  expect_identical(x$decision, "new subtrial")
  expect_identical(as.vector(x$next_dose), c(2L, 2L))
  expect_identical(x$candidate, c(dose_a = 3L, dose_b = 1L))
})

test_that("waterfall_next stops and checks its input", {
  m <- function(value) {
    out <- matrix(0, 2, 3)
    out[1, 1] <- value
    out
  }
  run <- function(...) {
    args <- utils::modifyList(
      list(target = 0.30, n_pts = m(3), n_tox = m(3), current = c(1, 1),
           cohort_size = 3), list(...))
    do.call(waterfall_next, args)
  }
  x <- run()
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "first_subtrial_no_mtd")
  expect_error(run(n_pts = matrix(3, 3, 2), n_tox = matrix(0, 3, 2)),
               "fewer levels")
  expect_error(run(n_cohort = 4), "n_cohort")
  expect_error(run(bound_mtd = NA), "bound_mtd")
})
