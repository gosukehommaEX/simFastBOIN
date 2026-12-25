graded_table <- function(max_n = 12, ...) {
  gboin_et_decision_table(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
                          score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
                          max_n = max_n, ...)
}

test_that("the limits are those of an independent program", {
  # Every total score of n patients, compared with 0.1413 and 0.3733 times
  # 1.5 n and with the beta posterior in Python. eta1 is 0.38 plus twelve
  # steps of 0.01, which is just below 0.5 in floating point, so a mean score
  # of 0.5 is high.
  tab <- graded_table()
  expect_s3_class(tab, "gboin_et_decision_table")
  expect_equal(tab$n, 1:12)
  expect_equal(tab$tox_low,
               c(0, 0, 0.5, 0.5, 1, 1, 1, 1.5, 1.5, 2, 2, 2.5))
  expect_equal(tab$tox_high,
               c(1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5.5, 6, 6.5, 7))
  expect_equal(tab$tox_excluded,
               c(NA, 3, 3.5, 4.5, 5, 6, 6.5, 7.5, 8, 8.5, 9, 10))
  expect_equal(tab$resp_high,
               c(1, 1.5, 2.5, 3, 4, 4.5, 5.5, 6, 7, 7.5, 8.5, 9))
  expect_equal(tab$resp_excluded, c(rep(NA, 8), 0, 0, 0, 1))
})

test_that("the scores 0 and 1 give the limits of BOIN-ET", {
  tab <- gboin_et_decision_table(target = 0.30, target_resp = 0.60,
                                 score = c(0, 1), score_resp = c(0, 1),
                                 max_n = 12)
  full <- boin_et_decision_table(target = 0.30, target_resp = 0.60, n = 1:12)
  bd <- boin_et_boundary(0.30, 0.60)
  for (n in 1:12) {
    part <- full[full$n == n, ]
    y <- 0:n
    expect_equal(tab$tox_low[n], max(y[y / n <= bd$lambda1]), info = n)
    expect_equal(tab$tox_high[n], min(y[y / n >= bd$lambda2]), info = n)
    expect_equal(tab$resp_high[n], min(y[y / n > bd$eta1]), info = n)
    out <- part$n_tox[part$tox_excluded]
    expect_equal(tab$tox_excluded[n], if (length(out)) min(out) else NA_real_,
                 info = n)
    out <- part$n_resp[part$resp_excluded]
    expect_equal(tab$resp_excluded[n], if (length(out)) max(out) else NA_real_,
                 info = n)
  }
})

test_that("the table agrees with gboin_et_next", {
  tab <- graded_table(6)
  score <- c(0, 0.5, 1, 1.5)
  for (total in seq(0, 9, 0.5)) {
    # Three untouched doses would explore, so the efficacy is kept high.
    k <- c(total %/% 1.5, total %% 1.5 == 1, total %% 1.5 == 0.5)
    n_grade <- cbind(c(3, 0, 0, 0), c(6 - sum(k), k[3], k[2], k[1]), 0)
    x <- gboin_et_next(
      target = 0.47 / 1.5, target_resp = 0.95 / 1.5, n_grade = n_grade,
      n_resp_grade = cbind(c(0, 0, 3), c(0, 0, 6), 0), current = 2,
      score = score, score_resp = c(0, 1, 1.5)
    )
    expect_equal(x$doses$tox_score[2], total)
    expect_identical(x$doses$excluded[2], total >= tab$tox_excluded[6],
                     info = total)
    expect_identical(x$decision == "de-escalate", total >= tab$tox_high[6],
                     info = total)
  }
})

test_that("the options reach the limits and invalid input is rejected", {
  expect_equal(graded_table(3, lambda2 = 0.5, lambda1 = 0.1,
                            eta1 = 0.5)$tox_high, c(1, 1.5, 2.5))
  expect_true(all(is.na(graded_table(6, cutoff_eli = 0.9999)$tox_excluded)))
  expect_error(graded_table(0), "max_n")
  expect_error(graded_table(3, cutoff_eli = 1.5), "cutoff_eli")
  expect_error(
    gboin_et_decision_table(0.3, 0.6, score = c(-1, 1), score_resp = c(0, 1),
                            max_n = 3), "score"
  )
})
