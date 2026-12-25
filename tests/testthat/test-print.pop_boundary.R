test_that("print.pop_boundary shows the cutoffs and the boundaries", {
  bd <- pop_boundary(0.25, 30)
  out <- capture.output(print(bd, cohort_size = 3))
  expect_match(out, "PoP decision boundaries", all = FALSE)
  expect_match(out, "cutoff transition : 2.5", all = FALSE, fixed = TRUE)
  expect_match(out, "cutoff exclusion  : 0.2083", all = FALSE, fixed = TRUE)
  expect_match(out[grep("^Escalate", out)], "0 +0 +1 +2 +2 +3 +4 +4 +5 +6")
  expect_match(out[grep("and below", out)], "NA +NA +NA +NA +0 +0 +1 +1")

  returned <- quiet_print(bd)
  expect_false(returned$visible)
  expect_identical(returned$value, bd)

  expect_output(print(bd, cohort_size = 40), "No sample size in the table")
  expect_error(print(bd, cohort_size = 0), "at least 1")
  expect_silent(try(print(bd, cohort_size = 0), silent = TRUE))
})
