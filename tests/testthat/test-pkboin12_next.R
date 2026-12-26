pk_rows <- function(tr) {
  data.frame(dose = tr$dose, cohort = tr$cohort, dlt = !is.na(tr$tox_time),
             resp = !is.na(tr$resp_time), pk = tr$pk)
}

pk_decide <- function(target) {
  function(patients, time) {
    rows <- pk_rows(patients)
    rows$dlt <- as.integer(rows$dlt)
    rows$resp <- as.integer(rows$resp)
    pkboin12_next(target = target, target_resp = 0.25, patients = rows,
                  n_doses = 5, pk_target = 6000, n_eli_pk = 3)
  }
}

test_that("pkboin12_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("PKBOIN-12", pk_decide(0.35))
  expect_identical(res$wrong[["decisions"]], 0L)
  expect_gte(res$seen[["decisions"]], 15L)
  other <- next_dose_differences("PKBOIN-12", pk_decide(0.15))
  expect_gt(other$wrong[["decisions"]], 0L)
})

test_that("a low exposure excludes a lower dose or stops the trial", {
  patients <- data.frame(
    dose = rep(1:2, each = 3), cohort = rep(1:2, each = 3), dlt = 0L,
    resp = 0L, pk = c(500, 520, 510, 900, 1000, 950)
  )
  run <- function(n_doses) {
    pkboin12_next(target = 0.35, target_resp = 0.25, patients = patients,
                  n_doses = n_doses, pk_target = 6000, n_eli_pk = 3)
  }
  x <- run(4)
  expect_gt(x$doses$prob_low[2], 0.95)
  expect_identical(x$doses$excluded, c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(x$next_dose, 3L)
  expect_match(x$note, "excluded for its PK values (mean 510 in 3 patients)",
               all = FALSE, fixed = TRUE)
  # Dose 2 is the highest dose.
  x <- run(2)
  expect_identical(x$decision, "stop")
  expect_identical(x$stop_reason, "low_exposure")
})

test_that("pkboin12_next rejects invalid data", {
  patients <- data.frame(dose = 1, cohort = 1, dlt = c(0, 0, 2), resp = 0,
                         pk = 1:3)
  run <- function(patients, ...) {
    pkboin12_next(target = 0.35, target_resp = 0.25, patients = patients,
                  n_doses = 3, pk_target = 6000, ...)
  }
  expect_error(run(patients), "0 or 1")
  patients$dlt <- 0
  expect_error(run(patients[names(patients) != "pk"]), "pk")
  expect_error(run(transform(patients, pk = 0:2)), "positive numbers")
  expect_error(run(patients, pk_low = 7000), "pk_low")
  expect_error(run(patients, n_eli_pk = 1), "n_eli_pk")
})
