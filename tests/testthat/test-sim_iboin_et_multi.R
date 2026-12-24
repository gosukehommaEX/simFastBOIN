test_that("sim_iboin_et_multi gives the results of the single scenarios", {
  first <- zhao_scenario(1)
  second <- zhao_scenario(9)
  args <- zhao_args(1, method = "marginal", n_trials = 200, seed = 21)
  args[c("p_true", "p_resp")] <- NULL
  res <- do.call(sim_iboin_et_multi, c(args, list(scenarios = list(
    list(name = "Right prior", p_true = first$p_true, p_resp = first$p_resp),
    list(name = "Wrong prior", p_true = second$p_true,
         p_resp = second$p_resp)
  ))))

  expect_s3_class(res, "boin_et_oc_multi")
  expect_identical(res$scenario_names, c("Right prior", "Wrong prior"))
  expect_identical(res$n_doses, 5L)

  one <- do.call(sim_iboin_et, c(args, second[c("p_true", "p_resp")]))
  two <- res$results[["Wrong prior"]]
  expect_equal(two$sel_percent, one$sel_percent)
  expect_equal(two$n_pts_dose, one$n_pts_dose)
  expect_identical(two$design, "M-iBOIN-ET")
  expect_identical(two$boundary$skeleton, first$skeleton)

  expect_output(print(res), "Wrong prior")
})

test_that("sim_iboin_et_multi rejects invalid input and reports progress", {
  sc <- zhao_scenario(1)
  args <- zhao_args(1, n_trials = 10)
  args[c("p_true", "p_resp")] <- NULL
  expect_error(do.call(sim_iboin_et_multi, c(args, list(scenarios = list()))),
               "scenarios")
  expect_message(
    do.call(sim_iboin_et_multi,
            c(args, list(verbose = TRUE, scenarios = list(
              A = sc[c("p_true", "p_resp")]
            )))),
    "Scenario 1 of 1: A"
  )
})
