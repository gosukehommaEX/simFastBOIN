test_that("print.two_stage_bf_boin_et_oc_multi shows every scenario", {
  args <- two_stage_args("A", n_trials = 30)
  args$p_true <- args$p_resp <- NULL
  res <- do.call(sim_two_stage_bf_boin_et_multi,
                 c(args, list(scenarios = two_stage_scenarios())))
  out <- capture.output(val <- print(res, digits = 2))
  expect_identical(val, res)
  expect_true(any(grepl("across 2 scenarios", out)))
  expect_true(any(grepl("Scenario 4", out)) && any(grepl("Scenario 7", out)))
  out <- capture.output(print(res, percent = TRUE))
  expect_true(any(grepl("(%)", out, fixed = TRUE)))
  expect_error(print(res, percent = 1), "percent")
  skip_if_not_installed("knitr")
  out <- capture.output(print(res, kable = TRUE))
  expect_true(any(grepl("^\\|", out)))
})
