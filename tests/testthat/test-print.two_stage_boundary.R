test_that("print.two_stage_boundary shows the design and the limits", {
  b <- two_stage_boundary(c(0.10, 0.15, 0.30, 0.45),
                          c(0.05, 0.45, 0.15, 0.35),
                          looks = c(18, 24, 30, 36))
  out <- capture.output(res <- print(b))
  expect_identical(res, b)
  expect_true(any(grepl("null        : 0.25 / 0.4", out, fixed = TRUE)))
  expect_true(any(grepl("alternative : 0.5 / 0.2", out, fixed = TRUE)))
  expect_true(any(grepl("power        : 0.099 / 0.978", out, fixed = TRUE)))
  row <- out[grepl("futility if # of responses <=", out, fixed = TRUE)]
  expect_true(grepl("3 +5 +7 +10$", row))
  expect_error(print(b, digits = -1), "digits")
})

test_that("a limit that cannot be reached is shown as NA", {
  b <- two_stage_boundary(c(0.10, 0.15, 0.30, 0.45),
                          c(0.05, 0.45, 0.15, 0.35), looks = c(3, 30))
  b$boundary$futility_resp[1L] <- -1L
  b$boundary$futility_tox[1L] <- 4L
  out <- capture.output(print(b))
  row <- out[grepl("futility if # of responses <=", out, fixed = TRUE)]
  expect_true(grepl("NA", row))
  row <- out[grepl("or # of DLTs >=", out, fixed = TRUE)]
  expect_true(grepl("NA", row))
})
