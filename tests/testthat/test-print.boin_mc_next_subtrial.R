test_that("print.boin_mc_next_subtrial shows the subtrial and the data", {
  x <- do.call(next_subtrial, mono_data())
  out <- capture.output(back <- print(x))
  expect_identical(back, x)
  expect_true(any(grepl("A3B1 -> A3B2 -> A4B2", out, fixed = TRUE)))
  expect_true(any(grepl("MTD A4, OBD A3", out, fixed = TRUE)))
  d <- mono_data()
  d$n_tox[, 1L] <- d$n_pts[, 1L]
  expect_output(print(do.call(next_subtrial, d)), "End of the trial")
})
