test_that("every scenario is run with the same design", {
  res <- do.call(sim_boin_mc_multi, boin_mc_multi_args())
  expect_s3_class(res, "boin_mc_oc_multi")
  expect_identical(res$scenario_names, names(boin_mc_scenarios()))
  one <- do.call(sim_boin_mc, boin_mc_args("A", n_trials = 60,
                                           keep_trials = FALSE))
  expect_identical(res$results[["Low toxicity"]]$sel_percent, one$sel_percent)
  expect_identical(res$results[["Low toxicity"]]$duration, one$duration)

  # The functions comparing designs read these results.
  oc <- oc_results("BOIN-MC" = res)
  expect_equal(
    oc$value[oc$scenario == "Low toxicity" & oc$metric == "duration"],
    one$duration
  )
})

test_that("verbose reports each scenario and bad scenarios are rejected", {
  msgs <- capture_messages(
    do.call(sim_boin_mc_multi, boin_mc_multi_args(verbose = TRUE))
  )
  expect_length(grep("^Scenario", msgs), 2L)
  args <- boin_mc_multi_args()
  args$scenarios <- list(list(p_true = matrix(0.1, 3, 3)))
  expect_error(do.call(sim_boin_mc_multi, args), "p_resp")
})
