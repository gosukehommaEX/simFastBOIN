test_that("the selected doses are those of an independent program", {
  for (setting in c("A", "B", "C", "D")) {
    fx <- pop_fixture(setting)
    oc <- do.call(sim_pop, pop_args(setting, keep_trials = TRUE))
    expect_identical(oc$trials$mtd, fx$mtd, info = setting)
    expect_equal(unname(oc$sel_percent),
                 100 * tabulate(fx$mtd, 5) / 40, info = setting)
    expect_equal(oc$percent_no_mtd, 100 * mean(is.na(fx$mtd)),
                 info = setting)
    expect_equal(unname(oc$n_pts_dose),
                 unname(colMeans(fx[paste0("n_", 1:5)])), info = setting)
  }
})

test_that("n_elimination matters for cohorts below three patients", {
  # Two DLTs among two patients at the lowest dose end the trial with a
  # target of 0.20. The rule from three patients then selects this dose.
  oc <- function(n_elimination) {
    do.call(sim_pop, pop_args("B", keep_trials = TRUE,
                              n_elimination = n_elimination))$trials
  }
  one <- oc(1)
  three <- oc(3)
  expect_identical(one$n_pts, three$n_pts)
  few <- one$n_pts[, 1] == 2 & one$n_tox[, 1] == 2
  expect_true(any(few))
  expect_true(all(is.na(one$mtd[few])))
  expect_true(all(three$mtd[few] == 1))
  expect_identical(one$mtd[!few], three$mtd[!few])
  expect_error(do.call(sim_pop, pop_args("B", n_elimination = 0)),
               "n_elimination")
})

test_that("Table 3 of Fu, Zhou and Lee (2025) is reproduced", {
  # Scenarios 1 and 3, 20,000 published trials
  published <- rbind(c(63.7, 26.1, 1.9, 0.1, 0.0, 0.0, 8.1),
                     c(0.2, 15.7, 50.7, 30.3, 3.0, 0.1, 0.0))
  p_true <- rbind(c(0.25, 0.35, 0.50, 0.60, 0.70, 0.80),
                  c(0.05, 0.10, 0.25, 0.32, 0.50, 0.60))
  for (i in 1:2) {
    oc <- sim_pop(target = 0.25, p_true = p_true[i, ], n_cohort = 36,
                  cohort_size = 1, titration = TRUE, n_elimination = 1,
                  n_trials = 20000, seed = 1)
    reproduced <- c(oc$sel_percent, oc$percent_no_mtd)
    p <- (published[i, ] + reproduced) / 200
    se <- 100 * sqrt(p * (1 - p) * 2 / 20000)
    expect_true(all(abs(reproduced - published[i, ]) <= 4 * se + 0.05))
  }
})

test_that("the result works like that of sim_boin", {
  oc <- sim_pop(target = 0.30, p_true = c(0.1, 0.3, 0.5), n_cohort = 8,
                cohort_size = 3, n_trials = 100, keep_trials = TRUE)
  expect_s3_class(oc, c("pop_oc", "boin_oc"), exact = TRUE)
  expect_identical(oc$design, "PoP")
  expect_equal(sum(oc$sel_percent) + oc$percent_no_mtd, 100)
  expect_equal(sum(oc$stop_reason_percent), 100)
  expect_identical(dim(oc$trials$subtherapeutic), c(100L, 3L))
  out <- capture.output(print(oc))
  expect_match(out, "PoP", all = FALSE)
  expect_match(out, "2.5", all = FALSE, fixed = TRUE)
  expect_identical(as.character(oc_results(PoP = oc)$design[1]), "PoP")
  said <- capture_messages(sim_pop(0.3, c(0.1, 0.3), 3, 3, n_trials = 5,
                                   verbose = TRUE))
  expect_identical(said, c("Simulating 5 trials ...\n",
                           "Selecting the MTD ...\n", "Done.\n"))
})
