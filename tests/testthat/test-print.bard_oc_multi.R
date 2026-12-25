test_that("print.bard_oc_multi shows every scenario in one table", {
  args <- bard_args("A", n_trials = 50, keep_trials = FALSE)
  scenarios <- list("First" = args[c("p_true", "p_resp")],
                    "Second" = bard_args("B")[c("p_true", "p_resp")])
  args$p_true <- args$p_resp <- NULL
  res <- do.call(sim_bard_multi, c(args, list(scenarios = scenarios)))
  out <- capture.output(back <- print(res))
  expect_identical(back, res)
  expect_true(any(grepl("across 2 scenarios", out)))
  expect_true(any(grepl("Second", out)))
  expect_equal(nrow(res$summary_table), 22L)
  out <- capture.output(print(res, percent = TRUE))
  expect_true(any(grepl("Patients in Stage 2 (%)", out, fixed = TRUE)))
  expect_error(print(res, percent = NA), "percent")
  skip_if_not_installed("knitr")
  out <- capture.output(print(res, kable = TRUE))
  expect_true(any(grepl("^\\|", out)))
})
