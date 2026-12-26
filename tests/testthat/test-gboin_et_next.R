score <- c(0, 0.5, 1, 1.5)
score_resp <- c(0, 1, 1.5)

grade_counts <- function(patients) {
  cut <- function(grade, n_cat) {
    grade[is.na(grade)] <- 1
    unclass(table(factor(grade, seq_len(n_cat)), factor(patients$dose, 1:4)))
  }
  list(n_grade = matrix(cut(patients$tox_grade, 4), 4),
       n_resp_grade = matrix(cut(patients$resp_grade, 3), 3))
}

decide <- function(target) {
  function(patients, time) {
    do.call(gboin_et_next, c(
      list(target = target, target_resp = 0.95 / 1.5, score = score,
           score_resp = score_resp,
           current = patients$dose[which.max(patients$cohort)]),
      grade_counts(patients)
    ))
  }
}

test_that("gboin_et_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("gBOIN-ET", decide(0.47 / 1.5))
  expect_identical(res$wrong[["decisions"]], 0L)
  expect_gte(res$seen[["decisions"]], 15L)
  other <- next_dose_differences("gBOIN-ET", decide(0.10))
  expect_gt(other$wrong[["decisions"]], 0L)
})

test_that("the scores 0 and 1 give the BOIN-ET decision table", {
  tab <- boin_et_decision_table(target = 0.30, target_resp = 0.60, n = 6)
  word <- c(E = "escalate", S = "stay", D = "de-escalate")
  for (i in which(tab$decision %in% names(word) & !tab$tox_excluded &
                    !tab$resp_excluded)) {
    count <- function(k) cbind(c(3, 0), c(6 - k, k), c(0, 0))
    x <- gboin_et_next(target = 0.30, target_resp = 0.60,
                       n_grade = count(tab$n_tox[i]),
                       n_resp_grade = count(tab$n_resp[i]), current = 2,
                       score = c(0, 1), score_resp = c(0, 1))
    expect_identical(x$decision, word[[tab$decision[i]]],
                     info = paste(tab$n_tox[i], tab$n_resp[i]))
  }
})

test_that("gboin_et_next rejects invalid counts", {
  good <- cbind(c(3, 0, 0, 0), 0)
  resp <- cbind(c(3, 0, 0), 0)
  run <- function(n_grade = good, n_resp_grade = resp, current = 1) {
    gboin_et_next(target = 0.3, target_resp = 0.6, n_grade = n_grade,
                  n_resp_grade = n_resp_grade, current = current,
                  score = score, score_resp = score_resp)
  }
  expect_identical(run()$next_dose, 2L)
  expect_error(run(n_grade = resp), "4 categories")
  expect_error(run(n_resp_grade = cbind(c(2, 0, 0), 0)), "same")
  expect_error(run(current = 2), "no patient")
  expect_error(run(current = 3), "dose level")
})

test_that("a dose excluded with a lower one is left for a lower dose", {
  # The data of the same test of tite_boin_et_next(), as counts.
  run <- function(...) {
    gboin_et_next(
      target = 0.30, target_resp = 0.60, current = 4, score = 0:1,
      score_resp = 0:1, n_grade = rbind(c(4, 5, 5, 9, 0), c(2, 1, 7, 3, 0)),
      n_resp_grade = rbind(c(6, 4, 12, 10, 0), c(0, 2, 0, 2, 0)), ...
    )
  }
  x <- run()
  expect_identical(which(x$doses$excluded), 3:5)
  expect_identical(x$next_dose, 2L)
  expect_match(x$note, "a mean toxicity score of 0.583 in 12 patients",
               all = FALSE)
  x <- run(boinet_compatible = TRUE)
  expect_identical(which(x$doses$excluded), 3L)
  expect_identical(x$next_dose, 5L)
})
