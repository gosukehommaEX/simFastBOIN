test_that("the decisions are those of the boundaries", {
  tab <- pop_decision_table(target = 0.25, max_n = 18)
  bd <- pop_boundary(target = 0.25, max_n = 18)
  expect_s3_class(tab, "pop_decision_table")
  expect_identical(dim(tab), c(19L, 18L))
  m <- unclass(tab)
  expect_identical(unname(m[1:4, "3"]), c("E", "S", "D", "DE"))
  # No DLT among 15 patients: the dose is subtherapeutic.
  expect_identical(unname(m[1:9, "15"]),
                   c("EE", "E", "E", "S", "S", "D", "D", "D", "DE"))
  count <- function(code) unname(colSums(m == code, na.rm = TRUE))
  n_low <- ifelse(is.na(bd$b_low), 0, bd$b_low + 1)
  expect_equal(count("EE"), n_low)
  expect_equal(count("EE") + count("E"),
               ifelse(is.na(bd$b_esc), 0, bd$b_esc + 1))
  expect_equal(count("D") + count("DE"),
               ifelse(is.na(bd$b_deesc), 0, bd$n - bd$b_deesc + 1))
  # The cells with more DLTs than patients are empty, the others are not.
  expect_identical(unname(is.na(m)), outer(0:18, 1:18, ">"))
})

test_that("the cutoffs are passed on", {
  tab <- pop_decision_table(0.25, 18, cutoff_exclusion = 0)
  expect_false(any(tab %in% c("EE", "DE")))
  expect_error(pop_decision_table(0.25, 0), "at least 1")
})
