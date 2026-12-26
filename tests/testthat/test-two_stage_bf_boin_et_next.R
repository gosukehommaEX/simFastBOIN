# Stage 1 of three simulated trials, see helper-next_dose.R; the column stage2
# holds the doses that the simulation took to Stage 2.
two_stage_trials <- function() {
  fx <- utils::read.csv(test_path("fixtures", "next_dose_two_stage.csv"),
                        stringsAsFactors = FALSE)
  split(fx, fx$trial)
}

decide <- function(patients, time, target = 0.30, n_escalation = 24, ...) {
  two_stage_bf_boin_et_next(
    target = target, target_resp = 0.25, patients = patients, time = time,
    n_doses = 5, window = 30, resp_window = 45, n_escalation = n_escalation,
    ...
  )
}

wrong_decisions <- function(target) {
  wrong <- c(decisions = 0L, backfill = 0L, second_stage = 0L)
  for (tr in two_stage_trials()) {
    escalation <- !is.na(tr$cohort)
    for (k in seq_len(max(tr$cohort, na.rm = TRUE))[-1L]) {
      row <- which(escalation & tr$cohort == k)[1L]
      x <- decide(tr[seq_len(row - 1L), ], tr$enter[row], target)
      wrong[1L] <- wrong[1L] + !identical(x$next_dose, tr$dose[row])
    }
    for (row in which(!escalation)) {
      x <- decide(tr[seq_len(row - 1L), ], tr$enter[row], target)
      wrong[2L] <- wrong[2L] + !identical(x$backfill$dose, tr$dose[row])
    }
    x <- decide(tr, max(tr$enter) + 45, target, escalation_ended = TRUE)
    stage2 <- as.integer(strsplit(tr$stage2[1L], " ")[[1L]])
    wrong[3L] <- wrong[3L] + !identical(x$next_dose, stage2)
  }
  wrong
}

test_that("two_stage_bf_boin_et_next takes the decisions of the trials", {
  expect_true(all(wrong_decisions(0.30) == 0L))
  # Another target is noticed.
  expect_gt(sum(wrong_decisions(0.15)), 0L)
})

test_that("the escalation ends and the second stage starts", {
  patients <- data.frame(
    dose = c(1, 1, 1, 2, 2, 2, 1, 3, 3, 3, 2),
    cohort = c(1, 1, 1, 2, 2, 2, NA, 3, 3, 3, NA),
    enter = c(0, 10, 20, 50, 60, 70, 80, 101, 110, 120, 125),
    tox_time = c(NA, NA, NA, NA, NA, NA, NA, NA, 118, NA, NA),
    resp_time = c(NA, 30, NA, 65, 80, NA, NA, 115, 125, NA, 140)
  )
  x <- decide(patients, 124, n_escalation = 9)
  expect_identical(x$decision, "wait")
  # Dose 1 has one response in three patients and another one followed for 44
  # of 45 days, and dose 2 two in three.
  expect_equal(x$backfill$values$value,
               40 + 60 * c(1 / (3 + 44 / 45), 2 / 3))
  expect_identical(x$backfill$dose, 2L)
  x <- decide(patients, 171, n_escalation = 9)
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "n_escalation")
  expect_output(print(x), "Decision: end the escalation", fixed = TRUE)
  expect_match(x$note, "escalation_ended", all = FALSE)

  # The last patient without a response is assessed for it until day 165.
  x <- decide(patients, 164, n_escalation = 9, escalation_ended = TRUE)
  expect_identical(x$decision, "wait")
  expect_match(x$reason, "1 has not")
  x <- decide(patients, 165, n_escalation = 9, escalation_ended = TRUE)
  expect_identical(x$decision, "second stage")
  # The DLT rate of dose 3, 1 / 3, is the closest to the target.
  expect_identical(x$next_dose, 2:3)
  expect_false(x$tie)
  expect_output(print(x), "start the second stage at doses 2 and 3")
})

test_that("a full dose ends the escalation and limits the cohort", {
  patients <- data.frame(dose = 1, cohort = rep(1:3, each = 3),
                         enter = 1:9, tox_time = c(1.5, 4.5, rep(NA, 7)),
                         resp_time = NA)
  # Two DLTs in nine patients: a stay with this value of 'p_saf'.
  x <- decide(patients, 60, p_saf = 0.05)
  expect_identical(x$decision, "stay")
  expect_length(x$note, 0L)
  x <- decide(patients, 60, p_saf = 0.05, n_earlystop = 11)
  expect_match(x$note, "at most 2 patients", all = FALSE)
  x <- decide(patients, 60, p_saf = 0.05, n_escalation = 10)
  expect_match(x$note, "at most 1 patient,", all = FALSE)
  x <- decide(patients, 60, p_saf = 0.05, n_earlystop = 9)
  expect_identical(x$stop_reason, "n_earlystop")
})

test_that("equal probabilities draw one of the open doses", {
  tr <- two_stage_trials()[[1L]]
  row <- which(is.na(tr$cohort) & tr$dose > 1)[1L]
  past <- tr[seq_len(row - 1L), ]
  set.seed(2)
  x <- replicate(40, decide(past, tr$enter[row], backfill = "equal")$backfill,
                 simplify = FALSE)
  open <- x[[1L]]$values
  expect_equal(open$value, rep(1 / nrow(open), nrow(open)))
  drawn <- vapply(x, function(b) b$dose, integer(1))
  expect_setequal(drawn, open$dose)
})

test_that("toxic data end the trial and invalid input is rejected", {
  patients <- data.frame(dose = 1, cohort = rep(1:2, each = 3), enter = 1:6,
                         tox_time = 1:6 + 0.5, resp_time = NA)
  x <- decide(patients, 60)
  expect_identical(x$stop_reason, "no_admissible_dose")
  expect_output(print(x), "stop the trial: every dose is excluded")
  x <- decide(patients, 60, escalation_ended = TRUE)
  expect_identical(x$decision, "stop")
  expect_error(decide(patients, 60, n_candidates = 1), "n_candidates")
  expect_error(decide(patients, 60, escalation_ended = NA),
               "escalation_ended")
  expect_error(decide(patients, 60, backfill = "both"), "arg")
})

test_that("DLTs that will exclude a backfilled dose are named", {
  patients <- data.frame(
    dose = c(1, 1, 1, 2, 2, 2, 1, 1, 1),
    cohort = c(1, 1, 1, 2, 2, 2, NA, NA, NA), enter = c(0:2, 40:45),
    tox_time = c(5, rep(NA, 5), 46:48), resp_time = c(3, rep(NA, 8))
  )
  x <- decide(patients, 50)
  expect_identical(x$decision, "wait")
  expect_match(x$note, "4 DLTs in 6 patients at dose 1, would exclude",
               all = FALSE)
  x <- decide(patients, 72)
  expect_identical(x$stop_reason, "no_admissible_dose")
  expect_match(x$note, "Dose 1 is excluded for its DLT data", all = FALSE)
})
