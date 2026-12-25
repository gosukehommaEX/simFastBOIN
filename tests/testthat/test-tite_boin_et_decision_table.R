test_that("the limits are the totals divided by the boundaries", {
  tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                     max_n = 12)
  expect_s3_class(tab, "tite_boin_et_decision_table")
  tox <- tab[tab$outcome == "toxicity", ]
  resp <- tab[tab$outcome == "efficacy", ]
  # lambda1 = 0.14, lambda2 = 0.35 and eta1 = 0.48; the numbers of patients
  # come from the beta posterior in Python.
  expect_equal(tox$total, 0:7)
  expect_equal(tox$ess_low, c(0, 1 / 0.14, rep(NA, 6)))
  expect_equal(tox$ess_high, c(0:4 / 0.35, Inf, Inf, Inf))
  expect_equal(tox$n_excluded, c(NA, NA, 2, 4, 6, 9, 11, 12))
  expect_equal(resp$total, 0:6)
  expect_equal(resp$ess_high, c(0:5 / 0.48, Inf))
  expect_equal(resp$n_excluded, c(10, rep(NA, 6)))
})

test_that("the table agrees with tite_boin_et_next", {
  tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                     max_n = 9)
  tox <- tab[tab$outcome == "toxicity", ]
  set.seed(8)
  seen <- integer(0)
  for (i in 1:60) {
    n <- 3 * sample(1:3, 1)
    # High efficacy at every dose, so that only the toxicity matters.
    late <- sample(c(0, 5, 15, 25), n, replace = TRUE)
    dlt <- runif(n) < 0.3
    patients <- data.frame(
      dose = c(1, 1, 1, rep(2, n)), cohort = rep(seq_len(n / 3 + 1), each = 3),
      enter = c(0, 0, 0, 100 - sort(late + 10, decreasing = TRUE)),
      resp_time = c(0, 0, 0, 100 - sort(late + 10, decreasing = TRUE)),
      tox_time = c(NA, NA, NA, ifelse(dlt, 95, NA))
    )
    x <- tite_boin_et_next(
      target = 0.30, target_resp = 0.60, patients = patients, time = 100,
      n_doses = 3, window = 30, resp_window = 5, min_completed_share = 0,
      n_earlystop = 99
    )
    row <- match(x$doses$n_tox[2], tox$total)
    ess <- x$doses$ess_tox[2]
    out <- !is.na(tox$n_excluded[row]) && n <= tox$n_excluded[row]
    expect_identical(x$doses$excluded[2], out)
    if (!out) {
      expect_identical(x$decision == "de-escalate", ess <= tox$ess_high[row])
    }
    seen <- c(seen, x$doses$n_tox[2])
  }
  expect_gt(length(unique(seen)), 3L)
})

test_that("graded scores give half totals", {
  tab <- tite_boin_et_decision_table(
    target = 0.47 / 1.5, target_resp = 0.95 / 1.5, max_n = 6,
    score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5)
  )
  tox <- tab[tab$outcome == "toxicity", ]
  expect_equal(diff(tox$total), rep(0.5, nrow(tox) - 1))
  bd <- boin_et_boundary(0.47 / 1.5, 0.95 / 1.5)
  expect_equal(tox$ess_high[2], 0.5 / 1.5 / bd$lambda2)
})

test_that("invalid input is rejected", {
  run <- function(...) {
    args <- utils::modifyList(list(target = 0.3, target_resp = 0.6, max_n = 6),
                              list(...))
    do.call(tite_boin_et_decision_table, args)
  }
  expect_error(run(max_n = 1.5), "max_n")
  expect_error(run(score = c(-1, 1)), "score")
  expect_error(run(score_resp = 0), "score_resp")
  expect_error(run(cutoff_eli_resp = 0), "cutoff_eli_resp")
})
