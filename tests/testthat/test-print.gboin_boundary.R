test_that("print.gboin_boundary shows the scores and the boundaries", {
  bd <- gboin_boundary(0.47 / 1.5, c(0, 0.5, 1, 1.5), 12)

  expect_output(print(bd), "gBOIN decision boundaries")
  expect_output(print(bd), "0.0, 0.5, 1.0, 1.5", fixed = TRUE)
  expect_output(print(bd), "0.47 (normalized 0.3133)", fixed = TRUE)
  out <- capture.output(print(bd, cohort_size = 3))
  expect_match(out[grep("Escalate if", out)], "1.0 +2.0 +3.0 +4.0")
  expect_match(out[grep("De-escalate if", out)], "2.0 +3.5 +5.5 +7.0")
  expect_match(out[grep("Eliminate if", out)], "3.5 +6.0 +8.0 +10.0")
  expect_false(any(grepl("Stop at the lowest dose", out)))

  returned <- quiet_print(bd)
  expect_false(returned$visible)
  expect_identical(returned$value, bd)
})

test_that("the safety boundary and unreachable boundaries are printed", {
  bd <- gboin_boundary(0.30, c(0, 1), 6, extrasafe = TRUE)
  out <- capture.output(print(bd))
  expect_match(out[grep("Eliminate if", out)], "NA +NA +3")
  expect_true(any(grepl("safety cutoff", out)))
  expect_match(out[grep("Stop at the lowest dose", out)], "NA +NA +2")

  expect_output(print(bd, cohort_size = 40), "No sample size in the table")
  expect_error(print(bd, cohort_size = 0), "at least 1")
})
