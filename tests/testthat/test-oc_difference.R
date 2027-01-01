p1 <- c(0.05, 0.12, 0.30, 0.45, 0.60)
p2 <- c(0.30, 0.45, 0.55, 0.65, 0.75)
p3 <- c(0.01, 0.05, 0.10, 0.20, 0.30)

difference_scenarios <- function() {
  list("Scenario 1" = p1, "Scenario 2" = p2, "Scenario 3" = p3)
}

difference_run <- function(f, ..., scenarios = difference_scenarios()) {
  args <- list(target = 0.30, scenarios = scenarios, n_cohort = 10,
               cohort_size = 3, n_trials = 200, seed = 20261226,
               keep_trials = TRUE, paired = TRUE)
  more <- list(...)
  args[names(more)] <- more
  do.call(f, args)
}

test_that("the differences are those of an independent program", {
  # BOIN and PoP trials simulated in Python from the same latent variables,
  # with standard errors from covariance matrices
  # (Validation/potential_outcomes/compare_difference.py).
  fx <- utils::read.csv(test_path("fixtures", "oc_difference.csv"),
                        stringsAsFactors = FALSE)
  d <- oc_difference(BOIN = difference_run(sim_boin_multi),
                     PoP = difference_run(sim_pop_multi),
                     truth = oc_scenarios(difference_scenarios(), 0.30))
  expect_s3_class(d, "oc_difference")
  expect_true(all(d$paired))
  expect_true(all(d$reference == "BOIN") && all(d$design == "PoP"))
  d <- d[d$metric != "duration", ]
  expect_identical(as.character(d$scenario), fx$scenario)
  expect_identical(d$metric, fx$metric)
  for (k in names(fx)[-(1:2)]) {
    expect_equal(d[[k]], fx[[k]], tolerance = 1e-7, info = k)
  }
})

# The two routes to the operating characteristics, the trials and the
# averages, give the same values.
expect_same_values <- function(..., truth) {
  sets <- list(...)
  d <- do.call(oc_difference, c(sets, list(truth = truth)))
  cmp <- do.call(oc_compare, c(sets, list(truth = truth)))
  for (s in unique(as.character(cmp$scenario))) {
    for (m in setdiff(unique(d$metric), "")) {
      row <- d[d$scenario == s & d$metric == m, ]
      at <- function(design) {
        cmp[cmp$scenario == s & cmp$design == design, m]
      }
      expect_equal(row$value_reference[1], unname(at(names(sets)[1])),
                   info = paste(names(sets)[1], m))
      for (i in seq_len(nrow(row))) {
        expect_equal(row$value[i], unname(at(as.character(row$design[i]))),
                     info = paste(row$design[i], m))
      }
    }
  }
  d
}

test_that("the values are those of oc_compare for every design", {
  q1 <- c(0.10, 0.25, 0.45, 0.50, 0.55)
  run <- function(f, ..., p_true = p1, p_resp = q1) {
    args <- list(target = 0.30, target_resp = 0.20, p_true = p_true,
                 p_resp = p_resp, n_cohort = 10, cohort_size = 3,
                 window = 1, accrual_rate = 3, n_trials = 60, seed = 3,
                 keep_trials = TRUE, paired = TRUE)
    more <- list(...)
    args[names(more)] <- more
    suppressWarnings(do.call(f, args[names(args) %in% names(formals(f))]))
  }
  skeleton <- c(0.1, 0.2, 0.3, 0.4, 0.5)
  # With DLTs of the last grade only, the mean score is the DLT probability.
  grade <- function(p) rbind(1 - p, 0, 0, p)
  score <- c(0, 0.5, 1, 1.5)
  boundary <- two_stage_boundary(
    h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
    looks = c(18, 24, 30, 36)
  )
  truth <- oc_scenarios(list("Scenario 1" = list(p_true = p1, p_resp = q1)),
                        target = 0.30, target_resp = 0.20)
  d <- expect_same_values(
    BOIN = run(sim_boin), PoP = run(sim_pop),
    iBOIN = run(sim_iboin, skeleton = skeleton, prior_ess = 3),
    gBOIN = run(sim_gboin, p_grade = grade(p1), score = score),
    "TITE-BOIN" = run(sim_tite_boin),
    "BF-BOIN" = run(sim_bf_boin, n_cap = 12),
    "BOIN-ET" = run(sim_boin_et), "TITE-BOIN-ET" = run(sim_tite_boin_et),
    "iBOIN-ET" = run(sim_iboin_et, skeleton = skeleton,
                     skeleton_resp = skeleton, prior_ess = 3),
    "BF-BOIN-ET" = run(sim_bf_boin_et), "MAB-BOIN" = run(sim_mab_boin),
    BOIN12 = run(sim_boin12), "TITE-BOIN12" = run(sim_tite_boin12),
    "PKBOIN-12" = run(sim_pkboin12, pk_true = 1:5, pk_target = 2),
    "U-BOIN" = run(sim_uboin, tox_upper = 0.35, resp_lower = 0.2),
    "Two-stage" = run(sim_two_stage_bf_boin_et, boundary = boundary),
    BARD = run(sim_bard),
    truth = truth
  )
  expect_true(all(d$paired))
  # The designs without a time axis have no duration.
  none <- is.na(d$difference[d$metric == "duration"])
  expect_true(all(none))

  p <- rbind(c(0.05, 0.10, 0.25), c(0.10, 0.30, 0.45))
  q <- rbind(c(0.10, 0.25, 0.40), c(0.20, 0.45, 0.55))
  truth <- oc_scenarios(list("Scenario 1" = list(p_true = p, p_resp = q)),
                        target = 0.30, target_resp = 0.20)
  expect_same_values(
    BOIN = run(sim_comb_boin, p_true = p),
    "Comb-BOIN12" = run(sim_comb_boin12, p_true = p, p_resp = q),
    "TITE-Comb-BOIN12" = run(sim_tite_comb_boin12, p_true = p, p_resp = q),
    "BOIN-ETC" = run(sim_boin_etc, p_true = p, p_resp = q),
    "BOIN-MC" = run(sim_boin_mc, p_true = p, p_resp = q),
    truth = truth
  )
})

test_that("the durations of two time-to-event designs are compared", {
  run <- function(f, ...) {
    f(target = 0.30, p_true = p1, n_cohort = 10, cohort_size = 3,
      window = 1, accrual_rate = 3, n_trials = 100, seed = 3,
      keep_trials = TRUE, paired = TRUE, ...)
  }
  a <- run(sim_tite_boin)
  b <- run(sim_bf_boin, p_resp = rep(0.3, 5), n_cap = 12)
  d <- oc_difference(TITE = a, BF = b, truth = oc_scenarios(list(p1), 0.30))
  d <- d[d$metric == "duration", ]
  gap <- b$trials$duration - a$trials$duration
  expect_equal(d$difference, mean(gap))
  expect_equal(d$se, stats::sd(gap) / 10)
  expect_equal(d$correlation,
               stats::cor(b$trials$duration, a$trials$duration))
})

test_that("independent and exact results have the usual standard errors", {
  truth <- oc_scenarios(list(p1), 0.30)
  run <- function(f, ...) {
    f(0.30, p1, 10, 3, n_trials = 200, keep_trials = TRUE, ...)
  }
  a <- run(sim_boin, seed = 1)
  b <- run(sim_pop, seed = 2)
  d <- oc_difference(a = a, b = b, "3+3" = oc_3p3(p1), truth = truth,
                     conf_level = 0.90)
  expect_false(any(d$paired))
  row <- d[d$design == "b" & d$metric == "pct_correct", ]
  v <- function(x) stats::var(100 * (!is.na(x$trials$mtd) &
                                       x$trials$mtd == 3)) / 200
  expect_equal(row$se, sqrt(v(a) + v(b)))
  expect_equal(row$se, row$se_independent)
  expect_equal(row$upper - row$lower, 2 * stats::qnorm(0.95) * row$se)
  expect_true(is.na(row$correlation) && is.na(row$efficiency))
  row <- d[d$design == "3+3" & d$metric == "pct_correct", ]
  expect_equal(row$value, unname(oc_3p3(p1)$sel_percent[3]))
  expect_equal(row$se, sqrt(v(a)))

  # The reference by its number or its name
  for (reference in list(2, "b")) {
    r <- oc_difference(a = a, b = b, truth = truth, reference = reference)
    expect_equal(r$difference[1], -d$difference[1])
    expect_true(all(r$reference == "b"))
  }
})

test_that("a correct dose that does not exist gives missing values", {
  p <- c(0.50, 0.60, 0.70)
  truth <- oc_scenarios(list("Scenario 1" = p), 0.20,
                        true_mtd = list(integer(0)))
  run <- function(f) {
    f(0.20, p, 5, 3, n_trials = 50, keep_trials = TRUE, paired = TRUE)
  }
  d <- oc_difference(a = run(sim_boin), b = run(sim_pop), truth = truth)
  expect_true(is.na(d$difference[d$metric == "pct_correct"]))
  expect_false(is.na(d$difference[d$metric == "pct_no_selection"]))
})

test_that("results that cannot be compared are refused", {
  truth <- oc_scenarios(list(p1), 0.30)
  run <- function(..., f = sim_boin, p = p1, n = 20) {
    f(0.30, p, 5, 3, n_trials = n, ...)
  }
  a <- run(keep_trials = TRUE, paired = TRUE)
  expect_error(oc_difference(a = a, truth = truth), "at least two")
  expect_error(oc_difference(a = a, b = run(paired = TRUE), truth = truth),
               "keep_trials = TRUE")
  expect_error(oc_difference(a = a, b = run(keep_trials = TRUE),
                             truth = truth), "same seed but are not paired")
  expect_error(oc_difference(a = a, truth = truth,
                             b = run(keep_trials = TRUE, paired = TRUE,
                                     n = 30)), "same number of trials")
  expect_error(oc_difference(a = a, b = a, truth = truth, reference = 3),
               "'reference'")
  expect_error(oc_difference(a = a, b = a, truth = truth, reference = "c"),
               "'reference'")
  expect_error(oc_difference(a = a, b = a), "oc_scenarios")
  expect_error(oc_difference(a = a, b = a, truth = truth, conf_level = 1),
               "conf_level")
  expect_error(oc_difference(a = a, b = a,
                             truth = oc_scenarios(list(p2), 0.30)),
               "differ between")
})

test_that("random scenarios are compared scenario by scenario", {
  sc <- random_tox_scenarios(400, 4, 0.30, seed = 6)
  run <- function(design, ..., seed = 1, paired = TRUE) {
    sim_random_scenarios(design, sc, ..., target = 0.30, n_cohort = 6,
                         cohort_size = 3, seed = seed, paired = paired)
  }
  boin <- run(sim_boin)
  pop <- run(sim_pop)
  d <- oc_difference(BOIN = boin, PoP = pop, conf_level = 0.90)
  expect_s3_class(d, "oc_difference")
  expect_identical(levels(d$scenario),
                   c("All scenarios", paste("MTD at dose", 1:4)))
  expect_true(all(d$paired))
  row <- d[d$scenario == "MTD at dose 2" & d$metric == "pct_correct", ]
  a <- pop$by_scenario$pct_correct[sc$mtd == 2]
  b <- boin$by_scenario$pct_correct[sc$mtd == 2]
  expect_equal(row$difference, mean(a) - mean(b))
  expect_equal(row$se, sd(a - b) / sqrt(100))
  expect_equal(row$se_independent, sqrt((var(a) + var(b)) / 100))
  expect_equal(row$correlation, cor(a, b))
  expect_equal(row$upper - row$difference, qnorm(0.95) * row$se)
  # The ratio of the averages, with the delta method
  row <- d[d$scenario == "All scenarios" &
             d$metric == "pct_patients_correct", ]
  part <- function(x) {
    n <- x$by_scenario$n_pts_correct
    total <- x$by_scenario$total_n_pts
    r <- sum(n) / sum(total)
    list(value = 100 * r, each = 100 * (n - r * total) / mean(total))
  }
  expect_equal(row$difference, part(pop)$value - part(boin)$value)
  # The position of the MTD is fixed in advance.
  within <- function(x) sqrt(mean(tapply(x, sc$mtd, var)) / 400)
  a <- part(pop)$each
  b <- part(boin)$each
  expect_equal(row$se, within(a - b))
  expect_equal(row$se_independent, sqrt(within(a)^2 + within(b)^2))

  # Numbers of trials may differ when the seeds do, and 3+3 is exact.
  more <- run(sim_boin, n_trials = 3, seed = 2, paired = FALSE)
  three <- sim_random_scenarios(oc_3p3, sc)
  d <- oc_difference("3+3" = three, BOIN = boin, More = more, reference = 2)
  expect_identical(levels(d$design), c("3+3", "More"))
  expect_true(all(is.na(d$difference[d$metric == "duration"])))
  expect_error(oc_difference(A = boin, B = run(sim_pop, paired = FALSE)),
               "same seed but are not paired")
  expect_error(oc_difference(A = boin), "at least two")
  expect_error(oc_difference(A = boin, B = pop, reference = "C"),
               "'reference' must be")
  expect_error(oc_difference(A = boin, B = pop,
                             truth = oc_scenarios(as.list(sc, 1:2), 0.30)),
               "belong in sim_random_scenarios()", fixed = TRUE)
})

test_that("only scenarios with a correct dose of both designs are compared", {
  x <- random_part()
  d <- oc_difference(BOIN = x$boin, BOIN12 = x$boin12)
  row <- d[d$scenario == "All scenarios" & d$metric == "pct_correct", ]
  both <- !is.na(x$boin12$by_scenario$pct_correct)
  expect_identical(sum(both), 2L)
  a <- x$boin12$by_scenario$pct_correct[both]
  b <- x$boin$by_scenario$pct_correct[both]
  expect_equal(row$value, mean(a))
  expect_equal(row$value_reference, mean(b))
  expect_equal(row$difference, mean(a - b))
  expect_equal(row$se, sd(a - b) / sqrt(2))
  # The other quantities use every scenario.
  row <- d[d$scenario == "All scenarios" & d$metric == "total_n_pts", ]
  expect_equal(row$value, mean(x$boin12$by_scenario$total_n_pts))
})
