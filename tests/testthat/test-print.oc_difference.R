test_that("print.oc_difference shows a block per scenario and design", {
  p <- c(0.10, 0.25, 0.40, 0.55)
  truth <- oc_scenarios(list("Scenario 1" = p), target = 0.30)
  run <- function(f, seed = 1, paired = TRUE) {
    f(0.30, p, 8, 3, n_trials = 60, seed = seed, keep_trials = TRUE,
      paired = paired)
  }
  a <- run(sim_boin)
  d <- oc_difference(BOIN = a, PoP = run(sim_pop), truth = truth)
  out <- capture.output(print(d))
  expect_match(out, "Scenario 1: PoP - BOIN (paired trials)", all = FALSE,
               fixed = TRUE)
  expect_match(out, "Efficiency", all = FALSE)
  row <- d[d$metric == "pct_correct", ]
  line <- paste(out[grep("Correct selection", out)], collapse = " ")
  expect_match(line, formatC(row$difference, format = "f", digits = 2),
               fixed = TRUE)
  expect_match(line, formatC(row$se, format = "f", digits = 3),
               fixed = TRUE)
  # Quantities without a value are left out.
  expect_false(any(grepl("Duration", out)))

  returned <- quiet_print(d, metrics = "total_n_pts", digits = 0)
  expect_false(returned$visible)
  expect_identical(returned$value, d)

  d <- oc_difference(BOIN = a, PoP = run(sim_pop, 2, FALSE), truth = truth)
  out <- capture.output(print(d, metrics = "pct_correct"))
  expect_match(out, "independent trials", all = FALSE)
  expect_false(any(grepl("Efficiency", out)))

  expect_error(print(d, metrics = "x"), "must name columns")
  expect_error(print(d, digits = -1), "digits")
  expect_error(print.oc_difference(data.frame(a = 1)), "oc_difference")
})

test_that("a part of the columns prints as a data frame", {
  p <- c(0.10, 0.25, 0.40, 0.55)
  run <- function(f) {
    f(0.30, p, 8, 3, n_trials = 60, seed = 1, keep_trials = TRUE,
      paired = TRUE)
  }
  d <- oc_difference(BOIN = run(sim_boin), PoP = run(sim_pop),
                     truth = oc_scenarios(list("Scenario 1" = p),
                                          target = 0.30))
  out <- capture.output(print(d[1, c("metric", "difference")]))
  expect_match(out[1], "^ +metric +difference$")
  expect_length(out, 2L)
})

test_that("the averages over random scenarios are printed first", {
  a <- random_small(paired = TRUE)
  b <- random_small(sim_pop, paired = TRUE)
  d <- oc_difference(BOIN = a, PoP = b)
  out <- capture.output(print(d))
  expect_identical(out[1],
                   "Difference from the reference design over 200 scenarios")
  expect_match(out, "All scenarios: PoP - BOIN (paired by scenario)",
               all = FALSE, fixed = TRUE)
  expect_false(any(grepl("MTD at dose", out)))
  out <- capture.output(print(d, scenarios = "MTD at dose 2"))
  expect_match(out, "MTD at dose 2: PoP - BOIN", all = FALSE)
  expect_false(any(grepl("All scenarios:", out)))
  expect_error(print(d, scenarios = "x"), "'scenarios' must hold names")
})
