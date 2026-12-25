pop_scenarios <- function() {
  list("MTD at dose 2" = c(0.10, 0.25, 0.40, 0.55),
       "MTD at dose 3" = c(0.05, 0.10, 0.25, 0.40))
}

test_that("sim_pop_multi runs every scenario with the same design", {
  run <- function(f, ...) {
    f(target = 0.25, ..., n_cohort = 12, cohort_size = 2, n_trials = 150,
      cutoff_transition = 2.3, cutoff_exclusion = 0.1, titration = TRUE,
      n_earlystop = 12, n_earlystop_rule = "simple", cutoff_eli = 0.9,
      n_elimination = 2, min_mtd_sample = 3, seed = 17, paired = TRUE)
  }
  res <- run(sim_pop_multi, scenarios = pop_scenarios())
  expect_s3_class(res, "boin_oc_multi")
  expect_identical(res$scenario_names, names(pop_scenarios()))
  expect_identical(res$n_doses, 4L)
  for (s in names(pop_scenarios())) {
    single <- run(sim_pop, p_true = pop_scenarios()[[s]])
    both <- c("sel_percent", "percent_no_mtd", "n_pts_dose", "settings")
    expect_identical(res$results[[s]][both], single[both])
  }
  expect_output(print(res), "MTD at dose 3")
})

test_that("sim_pop_multi reports the scenarios and keeps the trials", {
  said <- capture_messages(
    res <- sim_pop_multi(0.25, pop_scenarios(), 4, 3, n_trials = 10,
                         keep_trials = TRUE, verbose = TRUE)
  )
  expect_length(said, 2L)
  expect_match(said[2], "Scenario 2 of 2: MTD at dose 3")
  expect_identical(dim(res$results[[1]]$trials$n_pts), c(10L, 4L))
})
