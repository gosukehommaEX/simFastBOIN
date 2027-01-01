test_that("print.random_scenarios shows the average curves", {
  x <- random_tox_scenarios(1200, 3, 0.30)
  out <- capture.output(print(x))
  expect_identical(out[1], "1,200 random scenarios with 3 doses")
  expect_identical(out[2], "Target DLT probability: 0.3 ")
  line <- out[grep("^MTD at dose 2", out)]
  want <- colMeans(x$p_true[x$mtd == 2, ])
  expect_match(line, paste(formatC(want, format = "f", digits = 2),
                           collapse = " "), fixed = TRUE)
  expect_false(any(grepl("response", out)))

  x <- random_tox_resp_scenarios(30, 3, 0.30, 0.25)
  out <- capture.output(print(x, digits = 3))
  expect_match(out, "OBD: DLT probability below 0.359 and response",
               all = FALSE)
  expect_match(out, "Average response probabilities", all = FALSE)
  expect_length(grep("^OBD at dose", out), 6L)

  returned <- quiet_print(x)
  expect_false(returned$visible)
  expect_identical(returned$value, x)
  expect_error(print(x, digits = -1), "digits")
})
