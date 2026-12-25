test_that("print.bard_oc shows the design, the table and the balance", {
  oc <- do.call(sim_bard, bard_args("A"))
  out <- capture.output(res <- print(oc))
  expect_identical(res, oc)
  has <- function(text) any(grepl(text, out, fixed = TRUE))
  expect_true(has("BARD operating characteristics"))
  expect_true(has("backfill up to 12 per dose"))
  expect_true(has("minimization with probability 0.95"))
  expect_true(has("OBD by response rate (%)"))
  expect_true(has("Average duration (Stage 1 + Stage 2)"))
  # Known factors have an asterisk
  expect_true(has("X1*") && has("X2*") && !has("X3*"))

  out <- capture.output(print(oc, percent = TRUE))
  expect_true(has("Patients backfilled (%)"))
  expect_error(print(oc, percent = NA), "percent")

  out <- capture.output(print(do.call(sim_bard, bard_args("B"))))
  expect_true(has("Two-stage BOIN operating characteristics"))
  expect_true(has("no backfill") && has("simple, equal numbers"))
  skip_if_not_installed("knitr")
  out <- capture.output(print(oc, kable = TRUE))
  expect_true(any(grepl("^\\|", out)))
})
