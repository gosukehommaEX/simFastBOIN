test_that("print.random_oc shows the averages and their standard errors", {
  x <- random_small()
  out <- capture.output(print(x))
  expect_identical(out[1], "BOIN over 200 scenarios, 1 trial each")
  expect_identical(out[2], paste("Correct: the true MTD; overdose: true DLT",
                                 "probability above 0.3"))
  first <- out[grep("^All scenarios", out)[1]]
  expect_match(first, formatC(x$oc$pct_correct[1], format = "f", digits = 1),
               fixed = TRUE)
  second <- out[grep("standard error", out)[1]]
  expect_match(second, formatC(x$se$pct_correct[1], format = "f", digits = 2),
               fixed = TRUE)
  expect_match(out, "^MTD at dose 4 +50 ", all = FALSE)
  expect_false(any(grepl("Duration", out)))
  expect_true(all(nchar(out) <= 80))

  returned <- quiet_print(x, digits = 0)
  expect_false(returned$visible)
  expect_identical(returned$value, x)
  expect_error(print(x, digits = -1), "digits")
})

test_that("print.random_oc adapts to the design", {
  out <- capture.output(print(
    sim_random_scenarios(oc_3p3, random_tox_scenarios(20, 4, 0.30))
  ))
  expect_identical(out[1], "3+3 over 20 scenarios (exact for each scenario)")
  scen <- random_list()[1]
  x <- sim_random_scenarios(sim_bf_boin_et, scen, n_trials = 1500,
                            target = 0.30, target_resp = 0.25, n_cohort = 6,
                            cohort_size = 3, window = 1, accrual_rate = 3,
                            truth = oc_scenarios(scen, target = 0.30))
  out <- capture.output(print(x))
  expect_identical(out[1], "BF-BOIN-ET over 1 scenario, 1,500 trials each")
  expect_match(out, "Correct: the true OBD", all = FALSE)
  expect_match(out, "Duration", all = FALSE)
})
