test_that("print.gboin_et_decision_table shows the limits and the rules", {
  tab <- gboin_et_decision_table(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
                                 score = c(0, 0.5, 1, 1.5),
                                 score_resp = c(0, 1, 1.5), max_n = 9)
  out <- capture.output(val <- print(tab))
  expect_identical(val, tab)
  expect_match(out[1], "gBOIN-ET decision table")
  expect_match(out[grep("High toxicity if", out)], "1.0 1.5 2.0 2.5 3.0")
  expect_true(any(grepl("de-escalate", out)))
  out <- capture.output(print(tab, cohort_size = 3))
  expect_match(out[grep("High toxicity if", out)], ">= +2.0 +3.5 +5.5$")
  expect_error(print(tab, cohort_size = 20), "cohort_size|multiple")
})
