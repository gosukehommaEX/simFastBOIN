test_that("tite_comb_boin12_next takes the decisions of the simulated trials", {
  res <- next_dose_differences("TITE-Comb-BOIN12", next_dose_function("TITE-Comb-BOIN12"), c(3, 4))
  expect_identical(res$wrong, c(decisions = 0L, backfill = 0L))
  expect_gte(res$seen[["decisions"]], 15L)
  # Another target is noticed.
  other <- next_dose_differences("TITE-Comb-BOIN12",
                                 next_dose_function("TITE-Comb-BOIN12", 0.10),
                                 c(3, 4))
  expect_gt(sum(other$wrong), 0L)
})

test_that("tite_comb_boin12_next names the combinations", {
  patients <- two_cohorts()
  patients$dose_a <- 1
  patients$dose_b <- patients$dose
  args <- list(target = 0.35, target_resp = 0.25, patients = patients,
               time = 200, window = 30, resp_window = 60)
  x <- do.call(tite_comb_boin12_next, c(args, list(n_doses = c(2, 3))))
  expect_identical(x$dims, c(2L, 3L))
  expect_identical(x$current, c(dose_a = 1L, dose_b = 2L))
  expect_identical(colnames(x$next_dose), c("dose_a", "dose_b"))
  expect_equal(nrow(x$doses), 6L)
  # The same completed data as counts.
  count <- function(first, second) {
    m <- matrix(0, 2, 3)
    m[1, 1:2] <- c(first, second)
    m
  }
  y <- comb_boin12_next(target = 0.35, target_resp = 0.25,
                        n_pts = count(3, 3), n_tox = count(0, 1),
                        n_resp = count(1, 2), current = c(1, 2))
  expect_identical(x$next_dose, y$next_dose)
  expect_equal(x$doses$desirability, y$doses$desirability)
  expect_error(do.call(tite_comb_boin12_next, c(args, list(n_doses = 6))),
               "n_doses")
  args$patients <- two_cohorts()
  expect_error(do.call(tite_comb_boin12_next, c(args, list(n_doses = c(2, 3)))),
               "dose_a")
})
