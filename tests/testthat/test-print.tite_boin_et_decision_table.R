test_that("print.tite_boin_et_decision_table rounds towards the decision", {
  tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                     max_n = 9)
  out <- capture.output(val <- print(tab))
  expect_identical(val, tab)
  expect_match(out[1], "TITE-BOIN-ET decision table")
  # No DLT is low toxicity for every follow-up.
  expect_match(out[grep("^ +0 ", out)[1]], "always")
  # 1 / 0.14 = 7.1429 is a lower limit and 1 / 0.35 = 2.8571 an upper one.
  expect_true(any(grepl("ESS >= 7.15 +ESS <= 2.85", out)))
  expect_false(any(nchar(out) > 80))
  # A part of the table can be printed.
  expect_output(print(utils::head(tab, 2)), "Toxicity")
})
