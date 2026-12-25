scenarios <- list(
  "MTD 4" = list(p_true = c(0.05, 0.10, 0.15, 0.25, 0.45),
                 p_resp = c(0.10, 0.30, 0.45, 0.60, 0.65)),
  "Plateau" = list(p_true = c(0.05, 0.10, 0.15, 0.30, 0.45),
                   p_resp = c(0.10, 0.30, 0.45, 0.50, 0.52))
)

test_that("sim_mab_boin_multi runs every scenario with the same design", {
  res <- sim_mab_boin_multi(
    target = 0.30, target_resp = 0.25, scenarios = scenarios, n_cohort = 8,
    cohort_size = 3, window = 30, accrual_rate = 0.1, algorithm = "ucb",
    n_trials = 100, seed = 4
  )
  expect_s3_class(res, "mab_boin_oc_multi")
  expect_identical(res$scenario_names, names(scenarios))
  expect_identical(res$summary_table$Scenario[c(1, 8)], names(scenarios))
  one <- sim_mab_boin(
    target = 0.30, target_resp = 0.25, p_true = scenarios[[2]]$p_true,
    p_resp = scenarios[[2]]$p_resp, n_cohort = 8, cohort_size = 3,
    window = 30, accrual_rate = 0.1, algorithm = "ucb", n_trials = 100,
    seed = 4
  )
  expect_identical(res$results[[2]]$sel_percent, one$sel_percent)
  expect_identical(res$results[[2]]$algorithm, "ucb")
})

test_that("the results enter oc_results and oc_compare", {
  res <- sim_mab_boin_multi(
    target = 0.30, target_resp = 0.25, scenarios = scenarios, n_cohort = 6,
    cohort_size = 3, window = 30, accrual_rate = 0.1, n_trials = 30, seed = 4
  )
  long <- oc_results(res)
  expect_true(all(names(scenarios) %in% long$scenario))
  truth <- oc_scenarios(scenarios, target = 0.30, target_resp = 0.25)
  both <- oc_compare(
    MAB = res,
    BF = sim_bf_boin_et_multi(
      target = 0.30, target_resp = 0.25, scenarios = scenarios, n_cohort = 6,
      cohort_size = 3, window = 30, accrual_rate = 0.1, n_trials = 30,
      seed = 4
    ),
    truth = truth
  )
  expect_true(all(c("MAB", "BF") %in% both$design))
})

test_that("verbose reports each scenario and incomplete ones are rejected", {
  args <- list(target = 0.30, target_resp = 0.25, scenarios = scenarios,
               n_cohort = 4, cohort_size = 3, window = 30,
               accrual_rate = 0.1, n_trials = 5, seed = 4)
  msgs <- capture_messages(do.call(sim_mab_boin_multi,
                                   c(args, verbose = TRUE)))
  expect_length(grep("^Scenario", msgs), 2L)
  args$scenarios <- list(list(p_true = c(0.1, 0.2)))
  expect_error(do.call(sim_mab_boin_multi, args), "p_resp")
})
