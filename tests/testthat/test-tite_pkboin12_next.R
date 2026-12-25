test_that("tite_pkboin12_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("TITE-PKBOIN-12", next_dose_function("TITE-PKBOIN-12"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  # Another target is noticed.
  other <- next_dose_differences("TITE-PKBOIN-12",
                                 next_dose_function("TITE-PKBOIN-12", 0.15))
  expect_gt(sum(other$wrong), 0L)
})

test_that("tite_pkboin12_next needs the PK values", {
  args <- list(target = 0.35, target_resp = 0.25, time = 200, n_doses = 5,
               pk_target = 6000, window = 30, resp_window = 60)
  expect_error(do.call(tite_pkboin12_next,
                       c(args, list(patients = two_cohorts()))), "pk")
  patients <- two_cohorts(pk = c(1500, 2100, 1800, 3900, 4600, 3500))
  x <- do.call(tite_pkboin12_next, c(args, list(patients = patients)))
  expect_equal(x$doses$pk_mean[1:2], c(1800, 4000))
  expect_identical(x$settings$pk_low, 3600)
  expect_true(all(is.na(x$doses$pk_mean[3:5])))
  # The same data without pending patients give the PKBOIN-12 decision.
  y <- pkboin12_next(
    target = 0.35, target_resp = 0.25, n_doses = 5, pk_target = 6000,
    patients = data.frame(patients[c("dose", "cohort", "pk")],
                          dlt = c(0, 0, 0, 0, 1, 0),
                          resp = c(0, 1, 0, 1, 1, 0))
  )
  expect_identical(x$next_dose, y$next_dose)
  expect_equal(x$doses$desirability, y$doses$desirability)
})
