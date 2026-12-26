test_that("the trials follow the rules of the article and of the program", {
  for (setting in c("A", "B")) {
    tr <- do.call(sim_boin_mc, boin_mc_args(setting))$trials
    fx <- boin_mc_fixture(setting)
    counts <- c(n = "n_pts", bf = "n_bf", y = "n_tox", x = "n_resp")
    for (prefix in names(counts)) {
      expect_equal(unname(tr[[counts[[prefix]]]]), boin_mc_counts(fx, prefix))
    }
    for (part in c("mono_mtd", "mono_obd", "start", "n_subtrials",
                   "stop_reason", "obd_a", "obd_b")) {
      expect_equal(tr[[part]], fx[[part]])
    }
    expect_equal(tr$step, c("none", "higher", "lower")[fx$step + 1L])
    expect_equal(tr$duration_mono, fx$duration_mono, tolerance = 1e-6)
    expect_equal(tr$duration, fx$duration, tolerance = 1e-6)
  }
})

test_that("the summary agrees with the trials", {
  oc <- do.call(sim_boin_mc, boin_mc_args("A", n_trials = 400, seed = 5))
  tr <- oc$trials
  expect_s3_class(oc, "boin_mc_oc")
  expect_identical(oc$design, "BOIN-MC")
  expect_equal(sum(oc$sel_percent) + oc$percent_no_obd, 100)
  expect_equal(sum(oc$stop_reason_percent), 100)
  chosen <- table(factor(tr$obd_a, 1:3), factor(tr$obd_b, 0:2))
  expect_equal(unname(oc$sel_percent), unname(unclass(chosen)) / 4,
               ignore_attr = TRUE)
  expect_equal(unname(oc$n_pts_dose), unname(apply(tr$n_pts, 2:3, mean)))
  expect_equal(oc$total_n_pts, sum(oc$n_pts_dose))
  expect_equal(oc$duration, mean(tr$duration))

  # The combination of the highest true utility among those with a DLT
  # probability up to the target
  utility <- function(p, q) {
    100 * q * (1 - p) + 60 * q * p + 40 * (1 - q) * (1 - p)
  }
  args <- boin_mc_args("A")
  u <- utility(args$p_true, args$p_resp)
  u[args$p_true > 0.30] <- 0
  best <- which(u == max(u), arr.ind = TRUE)
  expect_equal(unname(oc$true_obd), unname(cbind(best[, 1L], best[, 2L] - 1)),
               ignore_attr = TRUE)
  expect_equal(oc$pct_true_obd_selected,
               oc$sel_percent[best[1L, , drop = FALSE]], ignore_attr = TRUE)

  # Every subtrial treats at most 18 patients in cohorts plus the backfill,
  # and the combinations follow drug A alone.
  expect_true(all(tr$n_bf <= tr$n_pts))
  expect_true(all(rowSums((tr$n_pts - tr$n_bf)[, , 1L]) <= 18))
  expect_true(all(tr$duration >= tr$duration_mono))
  expect_true(all(tr$start == ifelse(tr$mono_obd < tr$mono_mtd, tr$mono_obd,
                                     pmax(tr$mono_obd - 1, 1)),
                  na.rm = TRUE))
})

test_that("a trial without backfill is a chain of BOIN-ET subtrials", {
  oc <- do.call(sim_boin_mc, boin_mc_args("A", backfill = FALSE,
                                          n_trials = 100))
  expect_identical(oc$design, "BOIN-MC without backfill")
  expect_true(all(oc$trials$n_bf == 0))
  expect_equal(oc$total_n_bf, 0)
})

test_that("degenerate scenarios give the expected trials", {
  # Every patient has a DLT: the first subtrial ends at A1 after 6 patients
  # and there is no combination.
  all_tox <- matrix(1, 3, 3)
  oc <- do.call(sim_boin_mc, boin_mc_args("A", p_true = all_tox,
                                          event_time = "uniform"))
  expect_equal(oc$percent_no_obd, 100)
  expect_equal(oc$stop_reason_percent[["no_monotherapy_obd"]], 100)
  expect_equal(sum(oc$n_pts_dose[, 2:3]), 0)
  expect_equal(oc$mean_subtrials, 1)

  # No DLT and a response of every patient: every dose has the same utility,
  # so that the OBD of drug A alone is A1.
  oc <- do.call(sim_boin_mc, boin_mc_args("A", p_true = all_tox * 0,
                                          p_resp = all_tox,
                                          event_time = "uniform"))
  expect_true(all(oc$trials$mono_mtd == 3))
  expect_true(all(oc$trials$mono_obd == 1))
  expect_true(all(oc$trials$start == 1))
  expect_true(all(oc$trials$obd_a == 1 & oc$trials$obd_b == 0))
})

test_that("the seed reproduces the trials and the session state is kept", {
  set.seed(99)
  before <- .Random.seed
  a <- do.call(sim_boin_mc, boin_mc_args("A"))
  expect_identical(.Random.seed, before)
  b <- do.call(sim_boin_mc, boin_mc_args("A", keep_trials = FALSE))
  expect_identical(a$sel_percent, b$sel_percent)
  expect_null(b$trials)
})

test_that("invalid input is rejected", {
  fails <- function(pattern, ...) {
    expect_error(do.call(sim_boin_mc, boin_mc_args("A", ...)), pattern)
  }
  fails("p_true", p_true = c(0.1, 0.2, 0.3))
  fails("p_true", p_true = matrix(0.1, 3, 1), p_resp = matrix(0.2, 3, 1))
  fails("p_resp", p_resp = matrix(0.2, 2, 3))
  fails("target_resp_comb", target_resp_comb = 1.2)
  fails("n_cohort", n_cohort = 0)
  fails("n_earlystop", n_earlystop = 0)
  fails("n_elimination", n_elimination = 0)
  fails("backfill", backfill = NA)
  fails("backfill_extension", backfill_extension = -1)
  fails("boinmc_compatible", boinmc_compatible = "yes")
  fails("should be one of", comb_start = "highest")
  fails("resp_cor", resp_cor = 1)
  fails("window", window = 0)
  fails("psi00", psi00 = NA)
})

test_that("verbose reports the simulation", {
  msgs <- capture_messages(
    do.call(sim_boin_mc, boin_mc_args("A", n_trials = 5, verbose = TRUE))
  )
  expect_true(any(grepl("Simulating", msgs)))
})

test_that("a subtrial ends at a dose that only the responses exclude", {
  # Expected values from the independent program. If the subtrial went on at
  # such a dose, 2119 patients would be treated at the second level of drug A
  # alone.
  oc <- sim_boin_mc(
    target = 0.30, target_resp = 0.30,
    p_true = rbind(c(0.05, 0.10), c(0.10, 0.15), c(0.55, 0.60)),
    p_resp = rbind(c(0.35, 0.40), c(0.12, 0.20), c(0.15, 0.25)),
    target_resp_comb = 0.30, n_cohort = 10, cohort_size = 3, window = 1,
    resp_window = 1, accrual_rate = 3, n_earlystop = 12, n_elimination = 3,
    cutoff_eli = 0.85, cutoff_eli_resp = 0.85, backfill_extension = 0,
    n_trials = 200, keep_trials = TRUE, seed = 1
  )
  expect_equal(unname(apply(oc$trials$n_pts, 2:3, sum)),
               rbind(c(1900, 1767), c(1663, 1644), c(889, 117)))
  expect_equal(sum(is.na(oc$trials$obd_a)), 9)
})
