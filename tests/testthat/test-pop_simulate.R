test_that("the trials are those of an independent program", {
  for (setting in c("A", "B", "C", "D")) {
    fx <- pop_fixture(setting)
    args <- pop_args(setting)
    args$n_elimination <- NULL
    tr <- do.call(pop_simulate, args)
    count <- function(prefix) {
      unname(as.matrix(fx[paste0(prefix, "_", 1:5)]))
    }
    expect_equal(unname(tr$n_pts), count("n"), info = setting)
    expect_equal(unname(tr$n_tox), count("y"), info = setting)
    expect_equal(tr$cohorts_used, fx$cohorts_used, info = setting)
    expect_identical(tr$stop_reason, fx$stop_reason, info = setting)
  }
})

test_that("the excluded doses follow from the final data", {
  tr <- pop_simulate(target = 0.25, p_true = c(0.02, 0.05, 0.25, 0.55, 0.70),
                     n_cohort = 20, cohort_size = 3, n_trials = 300,
                     seed = 5)
  expect_s3_class(tr, c("pop_trials", "boin_trials"), exact = TRUE)
  bd <- tr$boundary
  # A dose that reaches a boundary at the end is excluded, with its side.
  at <- pmax(tr$n_pts, 1L)
  toxic <- tr$n_pts > 0 & tr$n_tox >= array(bd$b_elim[at], dim(at))
  low <- tr$n_pts > 0 & tr$n_tox <= array(bd$b_low[at], dim(at))
  low[is.na(low)] <- FALSE
  expect_true(any(toxic) && any(low))
  expect_true(all(tr$eliminated[toxic]))
  expect_true(all(tr$subtherapeutic[low & !tr$eliminated]))
  # All higher doses are excluded with a toxic one.
  expect_true(all(tr$eliminated[, 5] >= tr$eliminated[, 4]))
  expect_true(all(tr$subtherapeutic[, 1] >= tr$subtherapeutic[, 2]))
  # Without exclusion no trial ends early.
  none <- pop_simulate(target = 0.25, p_true = rep(0.9, 3), n_cohort = 8,
                       cohort_size = 3, n_trials = 20, cutoff_exclusion = 0)
  expect_true(all(none$stop_reason == "max_sample_size"))
  expect_true(all(rowSums(none$n_pts) == 24))
  expect_false(any(none$eliminated))
})

test_that("the titration treats one patient per dose until the first DLT", {
  run <- function(p) {
    pop_simulate(target = 0.25, p_true = p, n_cohort = 4, cohort_size = 3,
                 n_trials = 5, titration = TRUE)
  }
  # No DLT: up to the highest dose, which then gets the cohorts.
  tr <- run(rep(0, 4))
  expect_true(all(tr$n_pts[, 1:3] == 1) && all(tr$n_pts[, 4] == 9))
  # Certain DLTs: one patient and cohorts at the lowest dose.
  tr <- run(rep(1, 4))
  expect_true(all(tr$n_pts[, 1] == 4) && all(tr$n_pts[, -1] == 0))
  expect_true(all(tr$stop_reason == "all_doses_excluded"))
  expect_true(all(tr$cohorts_used == 1))
})

test_that("the seed is respected and restored", {
  set.seed(3)
  before <- .Random.seed
  a <- do.call(pop_simulate, pop_args("A", seed = 1))
  b <- do.call(pop_simulate, pop_args("A", seed = 1))
  expect_identical(a, b)
  expect_identical(.Random.seed, before)
  expect_output(print(a), "PoP")
})

test_that("invalid arguments are rejected", {
  expect_error(pop_simulate(0.25, c(0.1, 0.3), 5, 3, start_dose = 3),
               "'start_dose'")
  expect_error(pop_simulate(0.25, c(0.1, 1.3), 5, 3), "p_true")
  expect_error(pop_simulate(0.25, c(0.1, 0.3), 5, 3, titration = NA),
               "titration")
  expect_error(pop_simulate(0.25, c(0.1, 0.3), 5, 3, n_earlystop = 0),
               "n_earlystop")
  expect_error(pop_simulate(0.25, c(0.1, 0.3), 5, 3, paired = "yes"),
               "paired")
})
