test_that("each scenario matches its own simulation", {
  scenarios <- lapply(c("A", "B"), function(s) {
    pkboin12_args(s)[c("p_true", "p_resp", "pk_true")]
  })
  common <- c(list(target = 0.35, target_resp = 0.25, pk_target = 6000,
                   n_cohort = 10, cohort_size = 3, n_trials = 100, seed = 2,
                   n_star = 5, pk_low = 4000), pkboin12_timing("B"))
  oc <- do.call(sim_tite_pkboin12_multi,
                c(common, list(scenarios = scenarios)))
  expect_s3_class(oc, "boin12_oc_multi")
  expect_identical(oc$scenario_names, c("Scenario 1", "Scenario 2"))
  one <- do.call(sim_tite_pkboin12, c(common, scenarios[[2L]]))
  same <- setdiff(names(one), "call")
  expect_equal(oc$results[[2L]][same], one[same])
  expect_gt(oc$results[[1L]]$duration, 0)
})

test_that("invalid scenarios are rejected", {
  expect_error(
    sim_tite_pkboin12_multi(0.35, 0.25, list(list(p_true = 0.1)),
                            pk_target = 1, n_cohort = 4, cohort_size = 3,
                            window = 30, accrual_rate = 0.1),
    "pk_true"
  )
})
