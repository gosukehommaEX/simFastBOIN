decide <- function(target) {
  function(counts, current) {
    comb_boin12_next(target = target, target_resp = 0.25,
                     n_pts = counts$n_pts, n_tox = counts$n_tox,
                     n_resp = counts$n_resp, n_tox_resp = counts$n_tox_resp,
                     current = current)
  }
}

test_that("comb_boin12_next takes the decisions of the simulated trials", {
  res <- next_dose_cohort_differences("Comb-BOIN12", decide(0.35))
  expect_identical(res$wrong, 0L)
  expect_gte(res$seen, 20L)
  # Another target is noticed.
  other <- next_dose_cohort_differences("Comb-BOIN12", decide(0.10))
  expect_gt(other$wrong, 0L)
})

test_that("comb_boin12_next checks the counts", {
  m <- function(value) {
    out <- matrix(0, 2, 3)
    out[1, 1] <- value
    out
  }
  run <- function(...) {
    args <- utils::modifyList(
      list(target = 0.35, target_resp = 0.25, n_pts = m(3), n_tox = m(1),
           n_resp = m(2), current = c(1, 1)), list(...))
    do.call(comb_boin12_next, args)
  }
  x <- run()
  # Without the joint count the utility must not depend on it.
  expect_identical(run(n_tox_resp = m(1))$next_dose, x$next_dose)
  expect_error(run(psi11 = 50), "n_tox_resp")
  expect_error(run(n_tox_resp = m(2)), "n_tox_resp")
  expect_error(run(n_tox = m(4)), "exceed")
  expect_error(run(n_tox = matrix(0, 3, 3)), "dimensions")
  expect_error(run(n_pts = 1:3), "matrix")
  expect_error(run(n_resp = m(0.5)), "whole numbers")
  expect_error(run(current = c(2, 1)), "no patient")
  expect_error(run(current = 1), "dose levels")
})
