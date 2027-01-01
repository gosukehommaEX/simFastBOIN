test_that("many scenarios at once give the trials of single scenarios", {
  # All simulation functions are compared in
  # Validation/random_scenarios/check_all_designs.R of the development folder;
  # here one for every way in which the true values reach the engine.
  both <- random_list()
  tox <- lapply(both, `[`, "p_true")
  truth <- oc_scenarios(both, target = 0.30, target_resp = 0.20)
  common <- function(f, scen, ..., truth = oc_scenarios(both, 0.30)) {
    expect_same_trials(f, scen, target = 0.30, n_cohort = 6, cohort_size = 3,
                       ..., truth = truth)
  }
  x <- common(sim_boin, tox)
  expect_s3_class(x, "random_oc")
  expect_null(x$trials$n_resp)
  common(sim_tite_boin, tox, window = 1, accrual_rate = 3)
  common(sim_bf_boin, both, window = 1, accrual_rate = 3)
  x <- common(sim_boin12, both, target_resp = 0.20, resp_cor = 0.2,
              resp_cor_type = "binary", truth = truth)
  expect_identical(x$target_type, "OBD")
  expect_identical(dim(x$trials$n_resp), c(100L, 5L))
  common(sim_tite_boin12, both, target_resp = 0.20, resp_cor = 0.2,
         resp_cor_type = "binary", window = 1, accrual_rate = 3,
         event_time = "uniform")
  common(sim_bf_boin_et, both, target_resp = 0.20, window = 1,
         resp_window = 2, accrual_rate = 3)
  common(sim_bard, both, window = 1, accrual_rate = 3, n2 = 10,
         resp_cor = 0.3)
  pk <- lapply(both, function(z) c(z, list(pk_true = 5000 * z$p_true)))
  common(sim_pkboin12, pk, target_resp = 0.20, pk_target = 1500)
  expect_same_trials(sim_uboin, both, tox_upper = 0.35, resp_lower = 0.20,
                     n_cohort = 6, cohort_size = 3, resp_assoc = 0.3,
                     truth = truth)
})

test_that("grades, outcomes and combinations can be given as a list", {
  skip_if_not_installed("Iso")
  both <- random_list()
  grade <- function(p, w) rbind(1 - p, p * w[1], p * w[2], p * w[3])
  score <- c(0, 0.5, 1, 1.5)
  graded <- lapply(both, function(z) {
    list(p_grade = grade(z$p_true + 0.1, c(0.4, 0.35, 0.25)),
         p_resp_grade = grade(z$p_resp + 0.1, c(0.3, 0.4, 0.3)))
  })
  mean_score <- function(p) colSums(p * score) / 1.5
  truth <- oc_scenarios(lapply(graded, function(z) {
    list(p_true = mean_score(z$p_grade), p_resp = mean_score(z$p_resp_grade))
  }), target = 0.30)
  expect_same_trials(sim_gboin, lapply(graded, `[`, "p_grade"),
                     target = 0.30, score = score, n_cohort = 6,
                     cohort_size = 3, truth = truth)
  expect_same_trials(sim_tite_gboin_et, graded, target = 0.30,
                     target_resp = 0.40, score = score, score_resp = score,
                     n_cohort = 6, cohort_size = 3, window = 1,
                     accrual_rate = 3, truth = truth)

  outcome <- lapply(both, function(z) {
    list(p_outcome = with(z, cbind(p_true * (1 - p_resp),
                                   (1 - p_true) * (1 - p_resp),
                                   p_true * p_resp, (1 - p_true) * p_resp)))
  })
  truth <- oc_scenarios(both, target = 0.30)
  expect_same_trials(sim_uboin, outcome, tox_upper = 0.35, resp_lower = 0.20,
                     n_cohort = 6, cohort_size = 3, truth = truth)

  p <- matrix(c(0.05, 0.10, 0.20, 0.10, 0.20, 0.30, 0.15, 0.30, 0.45), 3)
  comb <- lapply(c(1, 0.5, 2), function(k) {
    list(p_true = k * p, p_resp = pmin(k * p + 0.2, 0.8))
  })
  truth <- oc_scenarios(comb, target = 0.30)
  x <- expect_same_trials(sim_comb_boin, lapply(comb, `[`, "p_true"),
                          target = 0.30, n_cohort = 6, cohort_size = 3,
                          truth = truth)
  expect_identical(levels(x$by_scenario$group),
                   c("1 true MTD", "2 true MTDs"))
  expect_same_trials(sim_comb_boin12, comb, target = 0.30,
                     target_resp = 0.20, n_cohort = 6, cohort_size = 3,
                     n_draws = 200, truth = truth)
})

test_that("the quantities are those of oc_compare()", {
  # One scenario needs no pairing to be compared.
  scen <- random_list()[1]
  truth <- oc_scenarios(scen, target = 0.30, target_resp = 0.20)
  x <- sim_random_scenarios(sim_tite_boin12, scen, n_trials = 300,
                            target = 0.30, target_resp = 0.20, n_cohort = 8,
                            cohort_size = 3, window = 1, accrual_rate = 3,
                            truth = truth, seed = 4)
  y <- sim_tite_boin12(target = 0.30, target_resp = 0.20,
                       p_true = scen[[1]]$p_true, p_resp = scen[[1]]$p_resp,
                       n_cohort = 8, cohort_size = 3, window = 1,
                       accrual_rate = 3, n_trials = 300, seed = 4)
  want <- oc_compare(D = y, truth = truth)
  metrics <- names(oc_metric_labels())
  expect_equal(unlist(x$oc[1, metrics]), unlist(want[metrics]),
               ignore_attr = TRUE)
  expect_equal(unlist(x$by_scenario[1, metrics]), unlist(want[metrics]),
               ignore_attr = TRUE)
  expect_identical(nrow(x$oc), 1L)
  expect_true(all(is.na(x$se$pct_correct)))
  expect_null(x$trials)
})

test_that("the averages and their standard errors are right", {
  x <- random_small(n_trials = 5, keep_trials = TRUE)
  by <- x$by_scenario
  expect_identical(nrow(by), 200L)
  expect_identical(x$oc$n_scenarios, c(200L, 50L, 50L, 50L, 50L))
  expect_identical(levels(x$oc$scenario),
                   c("All scenarios", paste("MTD at dose", 1:4)))
  part <- by[by$group == "MTD at dose 3", ]
  row <- x$oc$scenario == "MTD at dose 3"
  expect_equal(x$oc$pct_correct[row], mean(part$pct_correct))
  expect_equal(x$se$pct_correct[row], sd(part$pct_correct) / sqrt(50))
  # The position of the MTD is fixed in advance: the standard error over all
  # scenarios comes from the variances within the positions.
  within <- function(x) sqrt(mean(tapply(x, by$group, var)) / 200)
  expect_equal(x$se$pct_correct[1], within(by$pct_correct))
  expect_lt(x$se$total_n_pts[1], sd(by$total_n_pts) / sqrt(200))
  # The share of the patients is a ratio of averages, with the standard error
  # of a ratio estimator.
  r <- sum(by$n_pts_correct) / sum(by$total_n_pts)
  expect_equal(x$oc$pct_patients_correct[1], 100 * r)
  expect_equal(x$se$pct_patients_correct[1],
               100 * within(by$n_pts_correct - r * by$total_n_pts) /
                 mean(by$total_n_pts))
  # A random position of the MTD gives the usual standard error.
  free <- sim_random_scenarios(
    sim_boin, random_tox_scenarios(200, 4, 0.30, balanced = FALSE),
    target = 0.30, n_cohort = 6, cohort_size = 3
  )
  expect_equal(free$se$pct_correct[1],
               sd(free$by_scenario$pct_correct) / sqrt(200))
  # From the trials
  mtd <- rep(random_tox_scenarios(200, 4, 0.30)$mtd, each = 5)
  expect_equal(x$oc$pct_correct[1],
               100 * mean(!is.na(x$trials$selected) &
                            x$trials$selected == mtd))
  expect_identical(x$trials$scenario, rep(1:200, each = 5))
  expect_identical(dim(x$trials$n_tox), c(1000L, 4L))
})

test_that("the 3+3 design is exact in every scenario", {
  sc <- random_tox_scenarios(30, 4, 0.30)
  x <- sim_random_scenarios(oc_3p3, sc, mtd_rule = "expand")
  expect_identical(x$design, "3+3")
  expect_true(is.na(x$n_trials))
  for (s in c(1, 14, 30)) {
    y <- oc_3p3(sc$p_true[s, ], mtd_rule = "expand", overdose_cutoff = 0.30)
    row <- x$by_scenario[s, ]
    expect_equal(row$pct_correct, y$sel_percent[sc$mtd[s]])
    expect_equal(row$n_pts_correct, y$n_pts_dose[sc$mtd[s]])
    expect_equal(row$pct_overdose_selected, y$overdose$pct_trials_mtd_above)
    expect_equal(row$pct_patients_overdose, y$overdose$pct_patients)
    expect_equal(row$pct_no_selection, unname(y$percent_no_mtd))
    expect_equal(row$total_n_pts, y$total_n_pts)
  }
  expect_identical(sim_random_scenarios("oc_3p3", sc)$settings$fun, "oc_3p3")
  expect_error(sim_random_scenarios(oc_3p3, sc, n_trials = 10),
               "not simulated")
  expect_error(sim_random_scenarios(sim_3p3, sc), "design = oc_3p3")
})

test_that("the waterfall design is judged by its contour", {
  p <- matrix(c(0.03, 0.10, 0.28, 0.10, 0.30, 0.50), nrow = 2, byrow = TRUE)
  scen <- list(p, p + 0.35, rbind(p[1, ], c(0.45, 0.55, 0.65)))
  scen <- lapply(scen, function(z) list(p_true = z))
  run <- list(target = 0.30, cohort_size = 3, seed = 3)
  one <- do.call(sim_waterfall, c(scen[[1]], run, n_trials = 200))
  x <- do.call(sim_random_scenarios, c(
    list(design = sim_waterfall, scenarios = scen[1], n_trials = 200), run
  ))
  expect_equal(x$oc$pct_correct, one$pct_contour_selected)
  expect_equal(x$oc$pct_patients_correct, one$pct_patients_contour)
  expect_equal(x$oc$pct_no_selection, one$percent_no_mtd)
  expect_equal(x$oc$total_n_pts, one$total_n_pts)
  x <- do.call(sim_random_scenarios, c(
    list(design = sim_waterfall, scenarios = scen, n_trials = 50), run
  ))
  # The second scenario has no contour.
  expect_identical(as.character(x$by_scenario$group),
                   c("2 true MTDs", "No MTD", "1 true MTD"))
  expect_true(is.na(x$by_scenario$pct_correct[2]))
  expect_equal(x$oc$pct_correct[1], mean(x$by_scenario$pct_correct[-2]))
})

test_that("blocks of trials and seeds work", {
  sc <- random_tox_scenarios(3, 4, 0.30)
  run <- function(...) {
    sim_random_scenarios(sim_boin, sc, target = 0.30, n_cohort = 4,
                         cohort_size = 3, ...)
  }
  # More than 200,000 trials: one block per scenario, the first one with the
  # seed itself.
  x <- run(n_trials = 100001, seed = 2)
  first <- sim_boin(0.30, sc$p_true[1, ], 4, 3, n_trials = 100001, seed = 2)
  expect_equal(x$by_scenario$pct_correct[1], first$sel_percent[[1]])
  second <- sim_boin(0.30, sc$p_true[2, ], 4, 3, n_trials = 100001, seed = 2)
  expect_false(x$by_scenario$pct_correct[2] == second$sel_percent[[2]])
  expect_lt(abs(x$by_scenario$pct_correct[2] - second$sel_percent[[2]]), 1)

  set.seed(5)
  before <- .Random.seed
  a <- run(n_trials = 20, seed = 2)
  expect_identical(.Random.seed, before)
  expect_identical(run(n_trials = 20, seed = 2)$by_scenario, a$by_scenario)
  b <- run(n_trials = 20, seed = NULL)
  expect_false(identical(.Random.seed, before))
  set.seed(5)
  expect_identical(run(n_trials = 20, seed = NULL)$by_scenario, b$by_scenario)
})

test_that("the overdose cutoff follows the scenarios unless it is given", {
  sc <- random_tox_resp_scenarios(100, 4, 0.30, 0.25)
  run <- function(...) {
    sim_random_scenarios(sim_boin, sc, target = 0.30, n_cohort = 6,
                         cohort_size = 3, ...)
  }
  x <- run()
  expect_equal(x$overdose_cutoff, boin_lambda(0.30)$lambda_d)
  y <- run(overdose_cutoff = 0.30)
  expect_identical(y$overdose_cutoff, 0.30)
  expect_gt(y$oc$n_pts_overdose[1], x$oc$n_pts_overdose[1])
  expect_identical(random_small()$overdose_cutoff, 0.30)
  # The design selects an MTD, so that the scenarios are grouped by the MTD.
  expect_match(levels(x$by_scenario$group), "^MTD at dose")
  # No scenario is without a correct dose, but a list may have one.
  scen <- random_list()[c(1, 2)]
  truth <- oc_scenarios(scen, target = 0.25, target_resp = 0.20)
  z <- sim_random_scenarios(sim_boin12, scen, n_trials = 20, target = 0.25,
                            target_resp = 0.20, n_cohort = 6,
                            cohort_size = 3, truth = truth)
  expect_identical(levels(z$by_scenario$group), c("OBD at dose 2", "No OBD"))
  expect_true(is.na(z$oc$pct_correct[3]))
  expect_equal(z$oc$pct_correct[1], z$oc$pct_correct[2])
})

test_that("wrong arguments of sim_random_scenarios are refused", {
  sc <- random_tox_scenarios(10, 4, 0.30)
  run <- function(design = sim_boin, scenarios = sc, ..., n_cohort = 6) {
    sim_random_scenarios(design, scenarios, ..., target = 0.30,
                         n_cohort = n_cohort, cohort_size = 3)
  }
  expect_error(run(mean), "'design' must be oc_3p3 or a function")
  expect_error(run("sim_boin_multi"), "'design' must be")
  expect_error(run(n_trials = 0), "n_trials")
  expect_error(run(paired = 1), "paired")
  expect_error(run(p_true = 0.1), "belong in 'scenarios'")
  expect_error(run(verbose = TRUE), "'verbose' is not an argument")
  expect_error(run(n_cohorts = 5), "'n_cohorts' is not an argument")
  expect_error(sim_random_scenarios(sim_boin, sc, 1, 0.30), "must be named")
  expect_error(run(sim_bf_boin), "random_tox_resp_scenarios")
  expect_error(run(sim_gboin), "must be given as a list")
  expect_error(run(sim_comb_boin), "must be given as a list")
  expect_error(run(truth = 1), "'truth' is for scenarios given as a list")
  expect_error(run(scenarios = 1:3), "'scenarios' must be the result")
  expect_error(run(scenarios = list("a")), "each scenario must be")
  cut <- sc
  cut$p_true <- cut$p_true[1:5, ]
  expect_error(run(scenarios = cut), "do not fit together")
  cut <- sc
  cut$p_true[2, ] <- rev(cut$p_true[2, ])
  expect_error(run(scenarios = cut), "do not fit together")
  scen <- random_list()
  tox <- lapply(scen, `[[`, "p_true")
  expect_error(run(scenarios = tox), "need 'truth'")
  truth <- oc_scenarios(tox, target = 0.30)
  expect_s3_class(run(scenarios = tox, truth = truth), "random_oc")
  expect_error(run(scenarios = tox[4:1], truth = truth), "same order")
  expect_error(run(scenarios = lapply(tox, function(p) p / 2), truth = truth),
               "differ between 'scenarios' and 'truth'")
  expect_warning(run(scenarios = tox, truth = oc_scenarios(tox, 0.25)),
                 "made for a target of 0.25, not 0.3")
  flat <- lapply(scen, function(z) {
    z$p_resp <- rev(z$p_resp)
    z
  })
  expect_error(run(sim_boin12, scen, target_resp = 0.20, truth = oc_scenarios(
    flat, target = 0.30, target_resp = 0.20
  )), "response probabilities differ between")
  bad <- tox
  bad[[3]] <- bad[[3]][-1]
  expect_error(run(scenarios = bad, truth = truth), "of the same size")
  bad[[3]] <- c(0.1, 0.3, 0.2, 0.4, 0.5)
  expect_warning(run(scenarios = bad, truth = suppressWarnings(
    oc_scenarios(bad, target = 0.30)
  )), "decreases with the dose in scenario 3")
  bad[[3]] <- c(0.1, 0.2, 0.3, 0.4, 1.5)
  expect_error(run(scenarios = bad, truth = truth),
               "'p_true' of scenario 3 holds a value")
  pk <- lapply(scen, function(z) c(z, list(pk_true = 5000 * z$p_true)))
  pk[[2]]$pk_true <- rev(pk[[2]]$pk_true)
  expect_error(run(sim_pkboin12, pk, target_resp = 0.20, pk_target = 1500,
                   truth = oc_scenarios(scen, target = 0.30)),
               "'pk_true' of scenario 2 holds a value")
  grades <- list(list(p_grade = matrix(0.5, 2, 3)),
                 list(p_grade = matrix(0.4, 2, 3)))
  expect_error(sim_random_scenarios(sim_gboin, grades, target = 0.3,
                                    score = 0:1, n_cohort = 5,
                                    cohort_size = 3),
               "must add up to 1; see scenario 2")
  # The truth of graded outcomes is compared with the design.
  grades[[2]] <- grades[[1]]
  expect_error(sim_random_scenarios(sim_gboin, grades, target = 0.3,
                                    score = 0:1, n_cohort = 5,
                                    cohort_size = 3, truth = oc_scenarios(
                                      rep(list(c(0.1, 0.5, 0.5)), 2), 0.3)),
               "differ between the design and 'truth'")
  expect_warning(sim_random_scenarios(sim_boin, sc, target = 0.25,
                                      n_cohort = 6, cohort_size = 3),
                 "generated for a target of 0.3, not 0.25")
})
