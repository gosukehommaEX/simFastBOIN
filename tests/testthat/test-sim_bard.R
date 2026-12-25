test_that("the trials follow the rules of the article", {
  for (setting in c("A", "B")) {
    tr <- do.call(sim_bard, bard_args(setting))$trials
    fx <- bard_fixture(setting)
    expect_equal(unname(tr$n_stage1), bard_columns(fx, "n", 4))
    expect_equal(unname(tr$n_bf), bard_columns(fx, "b", 4))
    expect_equal(unname(tr$n_stage2), bard_columns(fx, "m", 4))
    for (a in 1:2) {
      expect_equal(tr$outcome[, a, ], bard_columns(fx, paste0("o", a), 4))
      expect_equal(tr$with_factor[, a, 1:2],
                   bard_columns(fx, paste0("f", a), 2))
    }
    for (part in c("mtd", "obd_margin", "obd_utility")) {
      expect_equal(tr[[part]], fx[[part]])
    }
    expect_equal(tr$duration_stage1, fx$duration_stage1, tolerance = 1e-6)
    expect_equal(tr$duration, fx$duration, tolerance = 1e-6)
  }
})

test_that("the first stage is that of sim_bf_boin() and of sim_boin()", {
  args <- bard_args("A", n_trials = 500, keep_trials = FALSE)
  oc <- do.call(sim_bard, args)
  stage1 <- do.call(sim_bf_boin, args)
  same <- c("sel_percent", "n_pts_dose", "n_tox_dose", "n_resp_dose",
            "n_bf_dose", "duration_mean", "stop_reason_percent")
  expect_identical(oc$stage1[same], stage1[same])
  expect_identical(oc$mtd_percent, stage1$sel_percent)
  expect_identical(oc$n_stage1_dose, stage1$n_pts_dose)
  expect_identical(oc$duration_stage1, stage1$duration_mean)

  # Without backfill the escalation agrees with the BOIN design.
  oc <- do.call(sim_bard, utils::modifyList(args, list(backfill = FALSE)))
  boin <- sim_boin(target = 0.25, p_true = args$p_true, n_cohort = 10,
                   cohort_size = 3, n_earlystop = 9, stay_on_1_of_3 = TRUE,
                   n_trials = 500, seed = args$seed)
  expect_equal(oc$mtd_percent, boin$sel_percent)
  expect_equal(oc$n_stage1_dose, boin$n_pts_dose)
  expect_equal(oc$total_n_bf, 0)
})

test_that("the summary agrees with the trials", {
  oc <- do.call(sim_bard, bard_args("A", n_trials = 400, seed = 5))
  tr <- oc$trials
  expect_s3_class(oc, "bard_oc")
  expect_identical(oc$design, "BARD")
  percent <- function(x) as.numeric(table(factor(x, levels = 1:4))) / 4
  expect_equal(unname(oc$sel_percent_margin), percent(tr$obd_margin))
  expect_equal(unname(oc$sel_percent_utility), percent(tr$obd_utility))
  expect_equal(unname(oc$mtd_percent), percent(tr$mtd))
  expect_equal(sum(oc$sel_percent) + oc$percent_no_obd, 100)
  expect_equal(oc$percent_two_doses + oc$percent_one_dose + oc$percent_no_mtd,
               100)
  expect_equal(oc$total_n_pts, oc$total_n_stage1 + oc$total_n_stage2)
  expect_equal(oc$duration, oc$duration_stage1 + oc$duration_stage2)

  # 40 patients at the two doses, 20 when the MTD is the lowest dose
  n <- tr$n_stage1 + tr$n_stage2
  two <- which(tr$mtd > 1L)
  one <- which(tr$mtd == 1L)
  pair <- n[cbind(two, tr$mtd[two])] + n[cbind(two, tr$mtd[two] - 1L)]
  expect_true(all(pair == 40))
  expect_true(all(n[one, 1L] == 20))
  expect_true(all(rowSums(tr$n_stage2)[is.na(tr$mtd)] == 0))
  expect_true(all(is.na(tr$obd_margin[is.na(tr$mtd)])))
  expect_equal(apply(tr$outcome[two, , ], 1L, sum), rep(40, length(two)))

  # Imbalance and differences, computed from the trials
  arm <- apply(tr$outcome[two, , ], 1:2, sum)
  share <- tr$with_factor[two, , 2L] / arm
  expect_equal(oc$imbalance[["X2"]], 100 * mean(abs(share[, 1] - share[, 2])))
  expect_equal(oc$imbalance_allocation, mean(abs(arm[, 1L] - arm[, 2L])))
  dlt <- (tr$outcome[two, , 1L] + tr$outcome[two, , 3L]) / arm
  p <- bard_args("A")$p_true
  err <- dlt[, 1L] - dlt[, 2L] - (p[tr$mtd[two] - 1L] - p[tr$mtd[two]])
  expect_equal(unname(oc$difference["DLT", ]), c(mean(err), mean(err^2)))
})

test_that("the selection is that of bard_select_obd()", {
  tr <- do.call(sim_bard, bard_args("A", n_trials = 300))$trials
  two <- which(tr$mtd > 1L)
  one <- bard_select_obd(tr$outcome[two, , ])
  low <- tr$mtd[two] - 1L
  expect_equal(tr$obd_margin[two], low + one$obd_margin - 1L)
  expect_equal(tr$obd_utility[two], low + one$obd_utility - 1L)
})

test_that("the components can be switched off one by one", {
  args <- bard_args("A", n_trials = 300, covariate_prob = 0.5)
  apart <- do.call(sim_bard, c(args, list(combine_stages = FALSE)))
  expect_identical(apart$design, "Two-stage BOIN")
  expect_true(all(rowSums(apart$trials$n_stage2) %in% c(0, 20, 40)))
  expect_equal(apart$trials$n_stage1,
               do.call(sim_bard, args)$trials$n_stage1)

  simple <- do.call(sim_bard, c(args, list(combine_stages = FALSE,
                                           randomization = "simple")))
  expect_equal(simple$imbalance_allocation, 0)
  # The minimization balances the known factors, not the unknown one.
  expect_lt(max(apart$imbalance[1:2]), 0.5 * min(simple$imbalance))
  expect_gt(apart$imbalance[["X3"]], 0.7 * simple$imbalance[["X3"]])

  # prob_min = 0.5 is a coin
  coin <- do.call(sim_bard, c(args, list(prob_min = 0.5)))
  expect_gt(coin$imbalance[["X1"]], 2 * apart$imbalance[["X1"]])

  rule <- do.call(sim_bard, c(args, list(obd_rule = "utility")))
  expect_identical(rule$sel_percent, rule$sel_percent_utility)
})

test_that("the intercepts give the response rates of the doses", {
  # Table S1 of Zhao et al. (2025), Scenario 1
  oc <- sim_bard(target = 0.25, p_true = c(0.12, 0.25, 0.42, 0.49, 0.55),
                 p_resp = c(0.181, 0.349, 0.439, 0.519, 0.596), n_cohort = 2,
                 cohort_size = 3, window = 1, accrual_rate = 3, n_trials = 5)
  expect_equal(unname(oc$intercept),
               c(-2.197, -1.099, -0.619, -0.201, 0.201), tolerance = 0.01)
  # Factors with other probabilities and an effect of zero
  effects <- c(0.8, 0)
  oc <- sim_bard(target = 0.25, p_true = c(0.1, 0.3), p_resp = c(0, 0.6),
                 n_cohort = 2, cohort_size = 3, window = 1, accrual_rate = 3,
                 covariate_effects = effects, covariate_prob = c(0.2, 0.7),
                 covariate_balanced = c(TRUE, FALSE), n_trials = 5)
  expect_equal(oc$intercept[["DL1"]], -Inf)
  b <- oc$intercept[["DL2"]]
  expect_equal(0.2 * plogis(b + 0.8) + 0.8 * plogis(b), 0.6)
})

test_that("degenerate scenarios give the expected trials", {
  # Every patient has a DLT: the trial stops at the lowest dose
  oc <- do.call(sim_bard, bard_args("A", p_true = rep(1, 4),
                                    dlt_time = "uniform"))
  expect_equal(oc$percent_no_mtd, 100)
  expect_equal(oc$percent_no_obd, 100)
  expect_equal(oc$total_n_stage2, 0)
  expect_true(all(is.na(oc$imbalance)) && is.na(oc$imbalance_allocation))
  expect_output(print(oc), "Trials that compare two doses         : 0%")

  # No DLT and only responses: the MTD is the highest dose and the margin rule
  # selects the dose below it. The utilities differ through the numbers of
  # patients, by way of the prior.
  oc <- do.call(sim_bard, bard_args("A", p_true = rep(0, 4),
                                    p_resp = rep(1, 4), dlt_time = "uniform"))
  expect_equal(oc$mtd_percent[["DL4"]], 100)
  expect_equal(oc$sel_percent_margin[["DL3"]], 100)
  arm <- apply(oc$trials$outcome, 1:2, sum)
  expect_equal(oc$trials$obd_utility, ifelse(arm[, 2L] > arm[, 1L], 4L, 3L))

  # No response: no dose meets the efficacy criterion
  oc <- do.call(sim_bard, bard_args("A", p_resp = rep(0, 4)))
  expect_equal(oc$percent_no_obd, 100)
})

test_that("the seed reproduces the trials and the session state is kept", {
  set.seed(99)
  before <- .Random.seed
  a <- do.call(sim_bard, bard_args("A"))
  expect_identical(.Random.seed, before)
  b <- do.call(sim_bard, bard_args("A", keep_trials = FALSE))
  expect_identical(a$sel_percent, b$sel_percent)
  expect_null(b$trials)
  args <- bard_args("A")
  args["seed"] <- list(NULL)
  c1 <- do.call(sim_bard, args)
  c2 <- do.call(sim_bard, args)
  expect_false(identical(c1$trials$outcome, c2$trials$outcome))
})

test_that("invalid input is rejected", {
  fails <- function(pattern, ...) {
    expect_error(do.call(sim_bard, bard_args("A", ...)), pattern)
  }
  fails("even", n2 = 41)
  fails("n2", n2 = 0)
  fails("covariate_effects", covariate_effects = c(1, NA, 2))
  fails("covariate_prob", covariate_prob = c(0.5, 0.5))
  fails("covariate_prob", covariate_prob = 1.5)
  fails("covariate_balanced", covariate_balanced = TRUE)
  fails("at least one factor", covariate_balanced = rep(FALSE, 3))
  fails("prob_min", prob_min = 0.4)
  fails("margin", margin = -0.1)
  fails("utility", utility = c(0, 30, 100))
  fails("tox_upper", tox_upper = 1)
  fails("cutoff_tox", cutoff_tox = 0)
  fails("cutoff_resp", cutoff_resp = 1)
  fails("prior_tox", prior_tox = c(1, 0))
  fails("backfill", backfill = NA)
  fails("combine_stages", combine_stages = 1)
  fails("should be one of", randomization = "block")
  fails("p_resp", p_resp = c(0.1, 0.2))
  fails("n_cap", n_cap = 0)
})

test_that("verbose reports the stages", {
  msgs <- capture_messages(
    do.call(sim_bard, bard_args("A", n_trials = 5, verbose = TRUE))
  )
  expect_true(any(grepl("first stage", msgs)))
  expect_true(any(grepl("second stage", msgs)))
})
