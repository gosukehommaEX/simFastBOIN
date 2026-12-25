test_that("print.pop_decision_table shows the table and the codes", {
  tab <- pop_decision_table(0.25, 18)
  out <- capture.output(print(tab, cohort_size = 3))
  expect_match(out, "Patients", all = FALSE)
  expect_match(out[grep("^ +0 ", out)][1], "E +E +E +E +EE +EE")
  expect_match(out, "EE = escalate and exclude this dose and below",
               all = FALSE)

  returned <- quiet_print(tab)
  expect_false(returned$visible)
  expect_identical(returned$value, tab)

  expect_output(print(tab, cohort_size = 40), "No sample size in the table")
  expect_error(print(tab, cohort_size = 0), "at least 1")
})
