test_that("print.boin_et_decision_table shows one matrix per sample size", {
  tab <- boin_et_decision_table(target = 0.30, target_resp = 0.60, n = c(3, 12))
  out <- capture.output(res <- print(tab))

  expect_identical(res, tab)
  expect_true(any(grepl("^3 patients", out)))
  expect_true(any(grepl("^12 patients", out)))
  expect_true(any(grepl("E/S/D", out)))
  # 12 patients without a response: the dose is no longer admissible.
  expect_true(any(grepl("\\*", out)))
})

test_that("a part of the columns prints as a data frame", {
  tab <- boin_et_decision_table(target = 0.30, target_resp = 0.60, n = 3)
  out <- capture.output(print(tab[tab$n_tox == 0, c("n_resp", "decision")]))
  expect_match(out[1], "^ +n_resp +decision$")
  expect_length(out, 5L)
})
