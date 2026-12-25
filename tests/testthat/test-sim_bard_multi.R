bard_scenarios <- function() {
  list(
    "Increasing" = bard_args("A")[c("p_true", "p_resp")],
    "Plateau" = list(p_true = c(0.04, 0.12, 0.25, 0.43),
                     p_resp = c(0.181, 0.349, 0.349, 0.359))
  )
}

bard_multi_args <- function(...) {
  args <- bard_args("A", n_trials = 100, keep_trials = FALSE, ...)
  args$p_true <- args$p_resp <- NULL
  c(args, list(scenarios = bard_scenarios()))
}

test_that("every scenario is run with the same design", {
  res <- do.call(sim_bard_multi, bard_multi_args())
  expect_s3_class(res, "bard_oc_multi")
  expect_identical(res$scenario_names, names(bard_scenarios()))
  one <- do.call(sim_bard, bard_args("A", n_trials = 100,
                                     keep_trials = FALSE))
  same <- setdiff(names(one), c("call", "stage1"))
  expect_identical(res$results[["Increasing"]][same], one[same])

  # The functions comparing designs read these results.
  oc <- oc_results("BARD" = res)
  expect_equal(
    oc$value[oc$scenario == "Increasing" & oc$metric == "duration"],
    one$duration
  )
  truth <- oc_scenarios(bard_scenarios(), target = 0.30, target_resp = 0.20,
                        psi00 = 30, psi11 = 50)
  cmp <- oc_compare("BARD" = res, truth = truth)
  expect_equal(cmp$pct_correct[cmp$scenario == "Increasing"],
               unname(one$sel_percent[3L]))
})

test_that("scenarios must carry DLT and response probabilities", {
  args <- bard_multi_args()
  args$scenarios <- list(list(p_true = c(0.1, 0.2)))
  expect_error(do.call(sim_bard_multi, args), "p_resp")
})

test_that("verbose reports each scenario", {
  msgs <- capture_messages(
    do.call(sim_bard_multi, bard_multi_args(verbose = TRUE))
  )
  expect_length(grep("^Scenario", msgs), 2L)
})
