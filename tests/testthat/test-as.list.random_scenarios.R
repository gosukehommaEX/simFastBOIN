test_that("random scenarios become a list of scenarios", {
  x <- random_tox_scenarios(6, 4, 0.30)
  all <- as.list(x)
  expect_named(all, paste("Scenario", 1:6))
  expect_identical(all[[4]], list(p_true = unname(x$p_true[4, ])))
  y <- random_tox_resp_scenarios(6, 4, 0.30, 0.25)
  some <- as.list(y, which = c(5, 2))
  expect_named(some, c("Scenario 5", "Scenario 2"))
  expect_identical(some[[1]], list(p_true = unname(y$p_true[5, ]),
                                   p_resp = unname(y$p_resp[5, ])))
  # The form of the _multi functions
  z <- sim_boin12_multi(target = 0.30, target_resp = 0.25, scenarios = some,
                        n_cohort = 5, cohort_size = 3, n_trials = 5)
  expect_named(z$results, names(some))
  expect_error(as.list(x, which = 7), "from 1 to 6")
  expect_error(as.list(x, which = c(1, 1)), "different numbers")
})
