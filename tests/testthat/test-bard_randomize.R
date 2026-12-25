two_factors <- function() {
  list(
    ecog = matrix(c(4, 8, 6, 4), nrow = 2,
                  dimnames = list(c("DL2", "DL3"), c("0", "1"))),
    liver = matrix(c(7, 6, 3, 6), nrow = 2,
                   dimnames = list(c("DL2", "DL3"), c("no", "yes")))
  )
}

test_that("the patient goes to the dose that leaves the smaller imbalance", {
  # ECOG 0: 4 and 8 patients; liver yes: 3 and 6. At DL2 |5 - 8| + |4 - 6| = 5,
  # at DL3 |4 - 9| + |3 - 7| = 9
  res <- bard_randomize(two_factors(), c("0", "yes"))
  expect_equal(res$dose, c("DL2", "DL3"))
  expect_equal(res$n, c(10, 12))
  expect_equal(res$imbalance, c(5, 9))
  expect_equal(res$probability, c(0.95, 0.05))
  res <- bard_randomize(two_factors(), c(1, 2), prob_min = 0.8)
  expect_equal(res$probability, c(0.8, 0.2))

  # ECOG 1: 6 and 4; liver no: 7 and 6. At DL2 3 + 2 = 5, at DL3 1 + 0 = 1
  expect_equal(bard_randomize(two_factors(), c("1", "no"))$probability,
               c(0.05, 0.95))
})

test_that("ties are split equally", {
  # ECOG 1 pulls to DL3 (6 and 4), liver yes to DL2 (3 and 6):
  # DL2 |7 - 4| + |4 - 6| = 5, DL3 |6 - 5| + |3 - 7| = 5
  res <- bard_randomize(two_factors(), c("1", "yes"))
  expect_equal(res$imbalance, c(5, 5))
  expect_equal(res$probability, c(0.5, 0.5))
  # The first patient of a trial
  first <- bard_randomize(matrix(0, 2, 3), 2)
  expect_equal(first$dose, 1:2)
  expect_equal(first$probability, c(0.5, 0.5))
})

test_that("more than two doses use the range", {
  counts <- list(matrix(c(5, 3, 3, 1, 1, 1), nrow = 3))
  # With the patient (5, 3, 3) becomes (6, 3, 3), (5, 4, 3) or (5, 3, 4)
  res <- bard_randomize(counts, 1, prob_min = 0.9)
  expect_equal(res$imbalance, c(3, 2, 2))
  expect_equal(res$probability, c(0.1, 0.45, 0.45))
  expect_equal(sum(res$probability), 1)
})

test_that("the probabilities are those used by sim_bard()", {
  # One factor and prob_min = 1: the numbers of patients with and without the
  # factor then never differ by more than one at the two doses
  oc <- sim_bard(target = 0.25, p_true = c(0.05, 0.25), p_resp = c(0.2, 0.4),
                 n_cohort = 4, cohort_size = 3, window = 1, accrual_rate = 3,
                 covariate_effects = 1, covariate_balanced = TRUE,
                 prob_min = 1, combine_stages = FALSE, n_trials = 200,
                 keep_trials = TRUE, seed = 1)
  two <- which(oc$trials$mtd == 2L)
  with <- oc$trials$with_factor[two, , 1L]
  n <- apply(oc$trials$outcome[two, , ], 1:2, sum)
  expect_true(all(abs(with[, 1L] - with[, 2L]) <= 1))
  without <- n - with
  expect_true(all(abs(without[, 1L] - without[, 2L]) <= 1))
})

test_that("invalid input is rejected", {
  counts <- two_factors()
  expect_error(bard_randomize(1:4, 1), "list of matrices")
  expect_error(bard_randomize(list(matrix(-1, 2, 2)), 1), "list of matrices")
  expect_error(bard_randomize(counts, "0"), "one level per matrix")
  expect_error(bard_randomize(counts, c("0", "maybe")), "column names")
  expect_error(bard_randomize(counts, c(1, 3)), "column names")
  expect_error(bard_randomize(counts, c("0", "no"), prob_min = 0.4),
               "prob_min")
  counts$liver[1L, 1L] <- 8
  expect_error(bard_randomize(counts, c("0", "no")), "same number|same doses")
})
