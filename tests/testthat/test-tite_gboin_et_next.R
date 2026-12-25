test_that("tite_gboin_et_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("TITE-gBOIN-ET", next_dose_function("TITE-gBOIN-ET"))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  # Another target is noticed.
  other <- next_dose_differences("TITE-gBOIN-ET",
                                 next_dose_function("TITE-gBOIN-ET", 0.10))
  expect_gt(sum(other$wrong), 0L)
})

test_that("tite_gboin_et_next gives the scores", {
  patients <- two_cohorts(tox_grade = c(NA, NA, NA, NA, 3, NA),
                          resp_grade = c(NA, 2, NA, 3, 2, NA))
  args <- list(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
               score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
               time = 100, n_doses = 4, window = 30, resp_window = 60)
  x <- do.call(tite_gboin_et_next, c(args, list(patients = patients)))
  expect_equal(x$doses$tox_score[1:2], c(0, 1))
  expect_equal(x$doses$resp_score[1:2], c(1, 2.5))
  expect_equal(x$doses$tox_mean[2], (1 / 1.5) / (2 + 1 / 3))
  expect_equal(x$doses$resp_mean[2], (2.5 / 1.5) / (2 + 1 / 6))
  # With the scores 0 and 1 the design is TITE-BOIN-ET.
  patients$tox_grade <- patients$resp_grade <- 2
  args$score <- args$score_resp <- c(0, 1)
  a <- do.call(tite_gboin_et_next, c(args, list(patients = patients)))
  args$score <- args$score_resp <- NULL
  b <- do.call(tite_boin_et_next, c(args, list(patients = patients)))
  expect_identical(a$next_dose, b$next_dose)
  expect_equal(a$doses$tox_mean, b$doses$tox_rate)
})

test_that("tite_gboin_et_next rejects invalid categories", {
  args <- list(target = 0.3, target_resp = 0.6, time = 100, n_doses = 4,
               score = c(0, 0.5, 1), score_resp = c(0, 0.5, 1), window = 30)
  expect_error(do.call(tite_gboin_et_next,
                       c(args, list(patients = two_cohorts()))), "tox_grade")
  patients <- two_cohorts(tox_grade = 4, resp_grade = 2)
  expect_error(do.call(tite_gboin_et_next,
                       c(args, list(patients = patients))), "from 2 to 3")
  args$score <- c(-1, 0.5, 1)
  expect_error(do.call(tite_gboin_et_next,
                       c(args, list(patients = patients))), "score")
})
