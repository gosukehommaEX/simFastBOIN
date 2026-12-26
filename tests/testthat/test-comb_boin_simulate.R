jss_p_true <- function() {
  matrix(c(0.02, 0.04, 0.08, 0.14,
           0.08, 0.25, 0.42, 0.48,
           0.25, 0.45, 0.50, 0.60), nrow = 3, byrow = TRUE)
}

test_that("comb_boin_simulate returns a well formed object", {
  trials <- comb_boin_simulate(
    target = 0.25, p_true = jss_p_true(), n_cohort = 10, cohort_size = 3,
    n_trials = 200, seed = 1
  )

  expect_s3_class(trials, "comb_boin_trials")
  expect_equal(dim(trials$n_pts), c(200L, 3L, 4L))
  expect_equal(dim(trials$n_tox), c(200L, 3L, 4L))
  expect_equal(dim(trials$eliminated), c(200L, 3L, 4L))
  expect_equal(dimnames(trials$n_pts)[[2L]], c("A1", "A2", "A3"))
  expect_equal(dimnames(trials$n_pts)[[3L]], c("B1", "B2", "B3", "B4"))
  expect_length(trials$cohorts_used, 200L)
  expect_length(trials$stop_reason, 200L)
  expect_type(trials$n_pts, "integer")
  expect_type(trials$eliminated, "logical")
})

test_that("simulated counts respect the design constraints", {
  trials <- comb_boin_simulate(
    target = 0.25, p_true = jss_p_true(), n_cohort = 10, cohort_size = 3,
    n_trials = 500, seed = 2
  )

  totals <- apply(trials$n_pts, 1L, sum)
  expect_true(all(trials$n_tox <= trials$n_pts))
  expect_true(all(totals <= 30))
  expect_true(all(totals > 0))
  expect_true(all(trials$cohorts_used >= 1 & trials$cohorts_used <= 10))
  expect_true(all(trials$stop_reason %in%
                    c("lowest_dose_eliminated", "lowest_dose_too_toxic",
                      "n_earlystop", "max_cohorts")))
})

test_that("the trials agree with a separate implementation in Python", {
  # Reference values from a port of BOIN::get.oc.comb() to Python, run on a
  # replica of R's Mersenne-Twister stream; the first four trials of each
  # setting, with the counts of each trial in column-major order.
  plain <- comb_boin_simulate(
    target = 0.25, p_true = jss_p_true(), n_cohort = 16, cohort_size = 3,
    n_earlystop = 100, n_trials = 4, seed = 6
  )
  expect_equal(as.integer(plain$n_pts[1, , ]),
               c(3, 6, 0, 3, 24, 0, 0, 12, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_tox[1, , ]),
               c(0, 0, 0, 0, 4, 0, 0, 7, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_pts[2, , ]),
               c(3, 6, 0, 9, 27, 3, 0, 0, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_tox[2, , ]),
               c(0, 0, 0, 0, 9, 2, 0, 0, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_pts[3, , ]),
               c(3, 6, 0, 6, 27, 3, 0, 3, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_tox[3, , ]),
               c(0, 0, 0, 0, 5, 2, 0, 2, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_pts[4, , ]),
               c(3, 12, 0, 6, 27, 0, 0, 0, 0, 0, 0, 0))
  expect_equal(as.integer(plain$n_tox[4, , ]),
               c(0, 1, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0))
  expect_equal(plain$stop_reason, rep("max_cohorts", 4L))

  titrated <- comb_boin_simulate(
    target = 0.25, p_true = jss_p_true(), n_cohort = 12, cohort_size = 3,
    n_earlystop = 18, titration = TRUE, n_trials = 4, seed = 11
  )
  expect_equal(as.integer(titrated$n_pts[1, , ]),
               c(1, 4, 3, 0, 18, 3, 0, 3, 0, 0, 0, 0))
  expect_equal(as.integer(titrated$n_tox[1, , ]),
               c(0, 0, 2, 0, 5, 2, 0, 2, 0, 0, 0, 0))
  expect_equal(as.integer(titrated$n_pts[2, , ]),
               c(1, 7, 0, 6, 13, 0, 0, 7, 4, 0, 0, 3))
  expect_equal(as.integer(titrated$n_tox[2, , ]),
               c(0, 0, 0, 1, 5, 0, 0, 3, 3, 0, 0, 2))
  expect_equal(as.integer(titrated$n_pts[3, , ]),
               c(1, 1, 19, 0, 0, 13, 0, 0, 3, 0, 0, 0))
  expect_equal(as.integer(titrated$n_tox[3, , ]),
               c(0, 0, 4, 0, 0, 5, 0, 0, 3, 0, 0, 0))
  expect_equal(as.integer(titrated$n_pts[4, , ]),
               c(1, 3, 0, 7, 13, 4, 0, 0, 10, 0, 0, 3))
  expect_equal(as.integer(titrated$n_tox[4, , ]),
               c(0, 0, 0, 0, 4, 2, 0, 0, 3, 0, 0, 2))
  expect_equal(titrated$stop_reason,
               c("n_earlystop", "max_cohorts", "n_earlystop", "max_cohorts"))
  expect_equal(titrated$cohorts_used, c(10L, 12L, 11L, 12L))
})

test_that("titration adds one patient per combination on the way up", {
  # With no DLT anywhere, titration climbs from A1B1 to the highest
  # combination, one patient at each of the J + K - 1 combinations on the way,
  # and every planned cohort is then treated there.
  p_true <- matrix(0, nrow = 3, ncol = 4)
  trials <- comb_boin_simulate(
    target = 0.25, p_true = p_true, n_cohort = 10, cohort_size = 3,
    n_earlystop = 100, titration = TRUE, n_trials = 50, seed = 3
  )

  totals <- apply(trials$n_pts, 1L, sum)
  expect_equal(totals, rep(3 + 4 - 2 + 10 * 3, 50))
  expect_true(all(trials$n_pts[, 3, 4] == 30L))
  expect_true(all(trials$n_tox == 0L))
})

test_that("without titration every trial uses all cohorts when nothing stops it", {
  p_true <- matrix(c(0.01, 0.02, 0.03,
                     0.02, 0.03, 0.04), nrow = 2, byrow = TRUE)
  cohort_size <- c(1, 1, 3, 3, 3, 3)
  trials <- comb_boin_simulate(
    target = 0.30, p_true = p_true, n_cohort = 6, cohort_size = cohort_size,
    n_earlystop = 100, n_trials = 100, seed = 4
  )

  expect_equal(trials$settings$max_total_pts, sum(cohort_size))
  expect_equal(apply(trials$n_pts, 1L, sum), rep(sum(cohort_size), 100))
  expect_true(all(trials$stop_reason == "max_cohorts"))
})

test_that("a toxic lowest combination stops the trial", {
  p_true <- matrix(c(0.90, 0.95,
                     0.95, 0.99), nrow = 2, byrow = TRUE)
  trials <- comb_boin_simulate(
    target = 0.30, p_true = p_true, n_cohort = 10, cohort_size = 3,
    n_trials = 100, seed = 5
  )

  expect_true(mean(trials$stop_reason == "lowest_dose_eliminated") > 0.9)
  stopped <- trials$stop_reason == "lowest_dose_eliminated"
  expect_true(all(trials$eliminated[stopped, 1, 1]))
  expect_true(all(trials$eliminated[stopped, 2, 2]))
})

test_that("the trial starts at start_dose", {
  trials <- comb_boin_simulate(
    target = 0.25, p_true = jss_p_true(), n_cohort = 1, cohort_size = 3,
    start_dose = c(2, 3), n_trials = 20, seed = 6
  )

  expect_true(all(trials$n_pts[, 2, 3] == 3L))
  expect_equal(apply(trials$n_pts, 1L, sum), rep(3L, 20))
})

test_that("the same seed reproduces the same trials", {
  args <- list(target = 0.25, p_true = jss_p_true(), n_cohort = 10,
               cohort_size = 3, n_trials = 100)

  first <- do.call(comb_boin_simulate, c(args, list(seed = 7)))
  second <- do.call(comb_boin_simulate, c(args, list(seed = 7)))
  other <- do.call(comb_boin_simulate, c(args, list(seed = 8)))

  expect_identical(first$n_pts, second$n_pts)
  expect_identical(first$n_tox, second$n_tox)
  expect_false(identical(first$n_tox, other$n_tox))
})

test_that("the state of the random number generator is restored", {
  set.seed(99)
  before <- .Random.seed
  invisible(comb_boin_simulate(
    target = 0.25, p_true = jss_p_true(), n_cohort = 5, cohort_size = 3,
    n_trials = 50, seed = 1
  ))
  expect_identical(.Random.seed, before)
})

test_that("invalid arguments are rejected", {
  expect_error(
    comb_boin_simulate(target = 0.25, p_true = c(0.1, 0.2, 0.3),
                       n_cohort = 10, cohort_size = 3),
    "p_true"
  )
  expect_error(
    comb_boin_simulate(target = 0.25, p_true = matrix(c(0.1, 1.2), 1),
                       n_cohort = 10, cohort_size = 3),
    "between 0 and 1"
  )
  expect_error(
    comb_boin_simulate(target = 0.25, p_true = jss_p_true(), n_cohort = 10,
                       cohort_size = 3, start_dose = 1),
    "start_dose"
  )
  expect_error(
    comb_boin_simulate(target = 0.25, p_true = jss_p_true(), n_cohort = 10,
                       cohort_size = 3, start_dose = c(4, 1)),
    "start_dose"
  )
  expect_warning(
    comb_boin_simulate(target = 0.25,
                       p_true = matrix(c(0.30, 0.20, 0.40, 0.50), 2),
                       n_cohort = 2, cohort_size = 3, n_trials = 5),
    "non-decreasing"
  )
})

# The scenario and the selected set of the BOIN-CS tests.
cs_p_true <- function() {
  matrix(c(0.05, 0.08, 0.12, 0.20,
           0.08, 0.12, 0.20, 0.30,
           0.12, 0.20, 0.30, 0.45,
           0.20, 0.30, 0.45, 0.60), nrow = 4, byrow = TRUE)
}
cs_dose_set <- function() {
  matrix(c(1, 1, 0, 0,
           0, 1, 1, 0,
           0, 0, 1, 1,
           0, 0, 1, 1) == 1, nrow = 4, byrow = TRUE)
}

test_that("a selected set agrees with a separate implementation in Python", {
  # Totals over 300 trials of a program written from Chen, Zhou, Nakajima and
  # He (2026), run on a replica of R's Mersenne-Twister stream, in
  # column-major order.
  totals <- function(x) as.integer(apply(x, c(2L, 3L), sum))
  cs <- comb_boin_simulate(
    target = 0.30, p_true = cs_p_true(), n_cohort = 15, cohort_size = 3,
    n_earlystop = 9, dose_set = cs_dose_set(), n_trials = 300, seed = 21
  )
  expect_equal(totals(cs$n_pts),
               c(1071, 0, 0, 0, 1206, 1530, 0, 0, 0, 2013, 2046, 756, 0, 0,
                 582, 186))
  expect_equal(totals(cs$n_tox),
               c(55, 0, 0, 0, 98, 168, 0, 0, 0, 418, 587, 328, 0, 0, 278,
                 109))

  ce <- comb_boin_simulate(
    target = 0.30, p_true = cs_p_true(), n_cohort = 15, cohort_size = 3,
    n_earlystop = 9, start_dose = c(3, 3), dose_set = cs_dose_set(),
    explore_deescalation = TRUE, n_trials = 300, seed = 22
  )
  expect_equal(totals(ce$n_pts),
               c(0, 0, 0, 0, 21, 117, 0, 0, 0, 987, 3057, 1026, 0, 0, 1125,
                 234))
  expect_equal(totals(ce$n_tox),
               c(0, 0, 0, 0, 4, 18, 0, 0, 0, 193, 893, 472, 0, 0, 511, 152))

  full <- comb_boin_simulate(
    target = 0.30, p_true = cs_p_true(), n_cohort = 15, cohort_size = 3,
    n_earlystop = 12, explore_deescalation = TRUE, n_trials = 300, seed = 23
  )
  expect_equal(totals(full$n_pts),
               c(1098, 642, 390, 522, 639, 831, 858, 816, 480, 1023, 1155,
                 618, 408, 837, 654, 198))
  expect_equal(totals(full$n_tox),
               c(60, 58, 36, 100, 48, 109, 154, 265, 42, 215, 348, 286, 72,
                 246, 293, 121))
})

test_that("the full set gives the trials of the design without a set", {
  args <- list(target = 0.30, p_true = cs_p_true(), n_cohort = 10,
               cohort_size = 3, titration = TRUE, n_trials = 100, seed = 5)
  without <- do.call(comb_boin_simulate, args)
  with <- do.call(comb_boin_simulate,
                  c(args, list(dose_set = matrix(TRUE, 4, 4))))
  expect_identical(with$n_pts, without$n_pts)
  expect_identical(with$n_tox, without$n_tox)
  expect_identical(with$stop_reason, without$stop_reason)
})

test_that("no patient is treated and nothing is eliminated outside the set", {
  p_true <- cs_p_true()
  p_true[!cs_dose_set()] <- NA
  for (titration in c(FALSE, TRUE)) {
    trials <- comb_boin_simulate(
      target = 0.20, p_true = p_true, n_cohort = 12, cohort_size = 3,
      titration = titration, dose_set = cs_dose_set(), n_trials = 200,
      seed = 6
    )
    outside <- rep(!cs_dose_set(), each = 200L)
    expect_equal(sum(trials$n_pts[outside]), 0L)
    expect_false(any(trials$eliminated[outside]))
    expect_true(any(trials$eliminated))
    expect_true(all(apply(trials$n_pts, 1L, sum) > 0L))
  }
})

test_that("an invalid dose_set is rejected", {
  run <- function(dose_set, ...) {
    comb_boin_simulate(target = 0.30, p_true = cs_p_true(), n_cohort = 2,
                       cohort_size = 3, n_trials = 2, dose_set = dose_set, ...)
  }
  expect_error(run(matrix(1, 4, 4)), "logical matrix")
  expect_error(run(matrix(TRUE, 3, 4)), "logical matrix")
  expect_error(run(rep(TRUE, 16)), "logical matrix")
  set <- cs_dose_set()
  set[1, 1] <- NA
  expect_error(run(set), "logical matrix")
  set[1, 1] <- FALSE
  expect_error(run(set), "lowest combination")
  expect_error(run(cs_dose_set(), start_dose = c(4, 1)),
               "starting combination")
  only <- matrix(FALSE, 4, 4)
  only[1, 1] <- TRUE
  expect_error(run(only), "at least two")
  # A2B4 can only be reached from above.
  set <- cs_dose_set()
  set[2, 4] <- TRUE
  expect_silent(run(set))
  set[2, 3] <- FALSE
  set[3, 2] <- TRUE
  expect_error(run(set), "A2B4")
  expect_error(run(NULL, explore_deescalation = NA), "explore_deescalation")

  p_true <- cs_p_true()
  p_true[2, 2] <- NA
  expect_error(
    comb_boin_simulate(target = 0.30, p_true = p_true, n_cohort = 2,
                       cohort_size = 3, dose_set = cs_dose_set()),
    "p_true"
  )
})

test_that("the arguments of version 2.3.0 keep their positions", {
  # The arguments added in 2.4.0 come last, so that calls with unnamed
  # arguments keep their meaning.
  added <- c("dose_set", "explore_deescalation", "paired")
  for (f in list(comb_boin_simulate, sim_comb_boin, sim_comb_boin_multi)) {
    args <- names(formals(f))
    expect_identical(utils::tail(args, 3L), added)
    expect_identical(args[length(args) - 3L], "seed")
  }
})
