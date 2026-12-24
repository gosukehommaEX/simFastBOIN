test_that("print.iboin_et_boundary shows the prior and the boundaries", {
  bd <- zhao_boundary()

  expect_output(print(bd), "J-iBOIN-ET decision boundaries")
  expect_output(print(bd), "Prior information")
  expect_output(print(bd), "Skeleton (response)", fixed = TRUE)
  expect_output(print(bd), "prior OBD            : DL3")
  expect_output(print(bd), "robust prior         : no")
  expect_output(print(bd), "DL5 stay if # of responses >", fixed = TRUE)
  expect_output(print(zhao_boundary(method = "marginal", robust = TRUE)),
                "M-iBOIN-ET decision boundaries.*robust prior         : yes")

  returned <- quiet_print(bd)
  expect_false(returned$visible)
  expect_identical(returned$value, bd)
})

test_that("cohort_size keeps the multiples of the cohort size", {
  bd <- zhao_boundary()

  out <- capture.output(print(bd, cohort_size = 3))
  header <- out[grep("^ +3 +6 +9", out)]
  expect_length(header, 1L)
  expect_false(grepl(" 4 ", header))
  expect_match(out[grep("DL1 escalate", out)],
               "0 +1 +1 +2 +2 +3 +3 +4 +4 +5")

  expect_output(print(bd, cohort_size = 40), "No sample size in the table")
  expect_error(print(bd, cohort_size = 0), "at least 1")
  expect_silent(try(print(bd, cohort_size = 0), silent = TRUE))
})

test_that("a de-escalation that cannot happen is printed as NA", {
  # A low skeleton worth many patients: one DLT in one patient escalates or
  # stays under the M-iBOIN-ET design
  bd <- iboin_et_boundary(0.30, 0.50, c(0.05, 0.30), c(0.3, 0.5), 10, 3,
                          method = "marginal")
  expect_gt(bd$b_deesc[1, "1"], 1L)
  out <- capture.output(print(bd))
  expect_match(out[grep("DL1 de-escalate", out)], "NA")
})
