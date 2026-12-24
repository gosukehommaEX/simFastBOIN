expect_two_stage_trials <- function(trials, fx) {
  expect_equal(unname(trials$n_stage1), two_stage_columns(fx, "n"))
  expect_equal(unname(trials$n_stage2), two_stage_columns(fx, "m"))
  expect_equal(trials$obd, ifelse(fx$obd == 0, NA, fx$obd))
  expect_equal(trials$claim, fx$claim == 1)
}

test_that("the trials follow the rules of the article", {
  for (setting in c("A", "B")) {
    args <- two_stage_args(setting)
    # Setting B also checks three candidate doses and a longer backfilling.
    if (setting == "B") {
      args <- c(args, list(n_candidates = 3, backfill_extension = 3))
    }
    tr <- do.call(sim_two_stage_bf_boin_et, args)$trials
    fx <- two_stage_fixture("article", setting)
    expect_two_stage_trials(tr, fx)
    expect_equal(unname(tr$n_tox), two_stage_columns(fx, "y"))
    expect_equal(unname(tr$n_resp), two_stage_columns(fx, "x"))
    expect_equal(tr$mtd_stage1, fx$mtd)
    expect_equal(tr$duration_stage1, fx$duration_stage1, tolerance = 1e-6)
    expect_equal(tr$duration, fx$duration, tolerance = 1e-6)
  }
})

test_that("bfboinet_compatible follows the 'bfboinet' package", {
  duration <- list(A = c(17.3, 29.8), B = c(15.7, 26.4))
  for (setting in c("A", "B")) {
    oc <- do.call(sim_two_stage_bf_boin_et,
                  two_stage_args(setting, bfboinet_compatible = TRUE))
    expect_two_stage_trials(oc$trials, two_stage_fixture("bfboinet", setting))
    # Average durations printed by the program
    expect_equal(round(c(oc$duration_stage1, oc$duration), 1),
                 duration[[setting]])
  }
})

test_that("the summary agrees with the trials", {
  args <- two_stage_args("A", n_trials = 400, seed = 5)
  oc <- do.call(sim_two_stage_bf_boin_et, args)
  tr <- oc$trials
  expect_s3_class(oc, "two_stage_bf_boin_et_oc")
  expect_identical(oc$design, "Two-stage BF-BOIN-ET")
  expect_equal(sum(oc$sel_percent) + oc$percent_no_obd, 100)
  expect_equal(sum(oc$stop_reason_percent), 100)
  expect_equal(sum(oc$outcome_percent), 100)
  expect_equal(unname(oc$sel_percent),
               as.numeric(table(factor(tr$obd, levels = 1:5))) / 4)
  expect_equal(unname(oc$claim_percent),
               as.numeric(table(factor(tr$obd[tr$claim], levels = 1:5))) / 4)
  expect_equal(unname(oc$n_pts_dose),
               unname(colMeans(tr$n_stage1 + tr$n_stage2)))
  expect_equal(oc$total_n_pts, oc$total_n_stage1 + oc$total_n_stage2)
  expect_equal(oc$duration, oc$duration_stage1 + oc$duration_stage2)

  # At most 12 patients at a dose in Stage 1 and 48 in total, and Stage 2
  # only at the candidate doses, whose number of patients is that of a look.
  n <- tr$n_stage1 + tr$n_stage2
  expect_true(all(tr$n_stage1 <= 12) && all(n <= 48))
  expect_true(all(tr$n_stage2[tr$candidate == 0] == 0))
  used <- tr$n_stage2 > 0
  expect_true(all(n[used] %in% c(24, 30, 36, 42, 48)))
  expect_true(all(rowSums(tr$candidate > 0) <= 2))
  expect_true(all(is.na(tr$obd) | !tr$claim | tr$outcome != "futility"))
})

test_that("degenerate scenarios give the expected trials", {
  # Every patient has a DLT: dose 1 is excluded once it has 6 patients.
  oc <- do.call(sim_two_stage_bf_boin_et,
                two_stage_args("A", p_true = rep(1, 5),
                               event_time = "uniform"))
  expect_equal(unname(oc$n_pts_dose), c(6, 0, 0, 0, 0))
  expect_equal(oc$stop_reason_percent[["no_admissible_dose"]], 100)
  expect_equal(oc$outcome_percent[["no_stage2"]], 100)
  expect_equal(oc$percent_no_obd, 100)

  # No DLT and no response: both candidates stop for futility at the first
  # look of 24 patients and no dose is selected.
  oc <- do.call(sim_two_stage_bf_boin_et,
                two_stage_args("A", p_true = rep(0, 5), p_resp = rep(0, 5)))
  expect_equal(oc$outcome_percent[["futility"]], 100)
  expect_equal(oc$percent_no_obd, 100)
  expect_true(all(oc$trials$looks_used == 1))

  # No DLT and only responses: all doses have the same utility, so that no
  # dose can stop the trial for efficacy before the last look.
  oc <- do.call(sim_two_stage_bf_boin_et,
                two_stage_args("A", p_true = rep(0, 5), p_resp = rep(1, 5),
                               event_time = "uniform"))
  expect_equal(oc$outcome_percent[["completed"]], 100)
  expect_true(all(oc$trials$claim))
})

test_that("the boundary can be the result of two_stage_boundary()", {
  limits <- two_stage_boundary(c(0.10, 0.15, 0.30, 0.45),
                               c(0.05, 0.45, 0.15, 0.35),
                               looks = c(18, 24, 30, 36))
  args <- two_stage_args("B")
  a <- do.call(sim_two_stage_bf_boin_et, args)
  args$boundary <- limits
  b <- do.call(sim_two_stage_bf_boin_et, args)
  expect_identical(a$trials, b$trials)
})

test_that("the seed reproduces the trials and the session state is kept", {
  set.seed(99)
  before <- .Random.seed
  a <- do.call(sim_two_stage_bf_boin_et, two_stage_args("A"))
  expect_identical(.Random.seed, before)
  b <- do.call(sim_two_stage_bf_boin_et,
               two_stage_args("A", keep_trials = FALSE))
  expect_identical(a$sel_percent, b$sel_percent)
  expect_null(b$trials)
})

test_that("verbose reports the simulation", {
  msgs <- capture_messages(
    do.call(sim_two_stage_bf_boin_et,
            two_stage_args("A", n_trials = 5, verbose = TRUE))
  )
  expect_true(any(grepl("Simulating", msgs)))
})

test_that("invalid input is rejected", {
  fails <- function(pattern, ...) {
    expect_error(do.call(sim_two_stage_bf_boin_et, two_stage_args("A", ...)),
                 pattern)
  }
  fails("n_escalation", n_escalation = 0)
  fails("n_candidates", n_candidates = 1)
  fails("n_earlystop", n_earlystop = 24)
  fails("n_elimination", n_elimination = 0)
  fails("backfill_extension", backfill_extension = -1)
  fails("bfboinet_compatible", bfboinet_compatible = NA)
  fails("should be one of", backfill = "random")
  fails("p_saf_resp", p_saf_resp = 0.3)
  fails("resp_cor", resp_cor = 1)
  fails("window", window = 0)
  fails("psi00", psi00 = NA)
  fails("start_dose", start_dose = 6)

  args <- two_stage_args("A")
  args$boundary <- 1:5
  expect_error(do.call(sim_two_stage_bf_boin_et, args), "two_stage_boundary")
  args$boundary <- two_stage_limits()
  args$boundary$efficacy_tox[1L] <- 2.5
  expect_error(do.call(sim_two_stage_bf_boin_et, args), "whole numbers")
  args$boundary$efficacy_tox[1L] <- 12
  expect_error(do.call(sim_two_stage_bf_boin_et, args), "cannot reach")
  args$boundary <- two_stage_limits()[2:1, ]
  expect_error(do.call(sim_two_stage_bf_boin_et, args), "increasing")
})
