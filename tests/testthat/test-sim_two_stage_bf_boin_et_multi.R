test_that("every scenario is run with the same design", {
  args <- two_stage_args("B", n_trials = 100, keep_trials = FALSE)
  args$p_true <- args$p_resp <- NULL
  res <- do.call(sim_two_stage_bf_boin_et_multi,
                 c(args, list(scenarios = two_stage_scenarios())))
  expect_s3_class(res, "two_stage_bf_boin_et_oc_multi")
  expect_identical(res$scenario_names, names(two_stage_scenarios()))
  one <- do.call(sim_two_stage_bf_boin_et,
                 two_stage_args("B", n_trials = 100, keep_trials = FALSE))
  expect_identical(res$results[["Scenario 7"]]$sel_percent, one$sel_percent)
  expect_identical(res$results[["Scenario 7"]]$duration, one$duration)

  # The functions comparing designs read these results.
  oc <- oc_results("Two-stage" = res)
  expect_equal(
    oc$value[oc$scenario == "Scenario 7" & oc$metric == "duration"],
    one$duration
  )
  truth <- oc_scenarios(two_stage_scenarios(), target = 0.30,
                        target_resp = 0.25)
  cmp <- oc_compare("Two-stage" = res, truth = truth)
  expect_equal(cmp$pct_correct[cmp$scenario == "Scenario 7"],
               unname(one$sel_percent[2L]))
  expect_equal(cmp$n_pts_correct[cmp$scenario == "Scenario 7"],
               unname(one$n_pts_dose[2L]))
})

test_that("scenarios must carry DLT and response probabilities", {
  args <- two_stage_args("A", n_trials = 5)
  args$p_true <- args$p_resp <- NULL
  expect_error(
    do.call(sim_two_stage_bf_boin_et_multi,
            c(args, list(scenarios = list(list(p_true = c(0.1, 0.2)))))),
    "p_resp"
  )
})

test_that("verbose reports each scenario", {
  args <- two_stage_args("A", n_trials = 5, verbose = TRUE)
  args$p_true <- args$p_resp <- NULL
  msgs <- capture_messages(
    do.call(sim_two_stage_bf_boin_et_multi,
            c(args, list(scenarios = two_stage_scenarios())))
  )
  expect_length(grep("^Scenario", msgs), 2L)
})
