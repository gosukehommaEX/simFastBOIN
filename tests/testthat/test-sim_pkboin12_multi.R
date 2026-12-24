pkboin12_scenarios <- function() {
  lapply(c(First = "A", Second = "B"), function(s) {
    pkboin12_args(s)[c("p_true", "p_resp", "pk_true")]
  })
}

test_that("each scenario matches its own simulation", {
  common <- list(target = 0.35, target_resp = 0.25, pk_target = 6000,
                 n_cohort = 10, cohort_size = 3, n_trials = 200, pk_cv = 0.3,
                 pk_min_rule = "closest_below", n_eli_pk = 9, seed = 2)
  oc <- do.call(sim_pkboin12_multi,
                c(common, list(scenarios = pkboin12_scenarios())))
  expect_s3_class(oc, "boin12_oc_multi")
  expect_identical(oc$scenario_names, c("First", "Second"))
  one <- do.call(sim_pkboin12, c(common, pkboin12_scenarios()$Second))
  same <- setdiff(names(one), "call")
  expect_equal(oc$results$Second[same], one[same])
  # Seven rows per scenario, with the true mean PK values.
  expect_identical(nrow(oc$summary_table), 14L)
  row <- oc$summary_table[oc$summary_table$Item == "True mean PK value", ]
  expect_equal(unname(unlist(row[2L, paste0("DL", 1:5)])),
               pkboin12_scenarios()$Second$pk_true)
})

test_that("invalid scenarios are rejected", {
  sc <- pkboin12_scenarios()
  one <- function(scenarios, ...) {
    sim_pkboin12_multi(0.35, 0.25, scenarios, pk_target = 6000, n_cohort = 4,
                       cohort_size = 3, n_trials = 5, ...)
  }
  expect_error(one(list()), "scenarios")
  expect_error(one(list(sc$First[c("p_true", "p_resp")])), "pk_true")
  bad <- sc
  bad$Second$pk_true <- c(1, 2)
  expect_error(one(bad), "pk_true")
  msgs <- capture_messages(one(sc, verbose = TRUE))
  expect_identical(sum(grepl("Scenario [12] of 2", msgs)), 2L)
})
