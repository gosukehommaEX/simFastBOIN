path <- function(x) paste0("A", x$subtrial$dose_a, "B", x$subtrial$dose_b)

test_that("the subtrials follow Figure 1 of the article", {
  # Nothing treated yet: drug A alone
  zero <- matrix(0, 4, 3)
  first <- next_subtrial(zero, zero, zero)
  expect_identical(first$step, "1")
  expect_identical(path(first), paste0("A", 1:4, "B0"))

  # The combination starts at the OBD when it is below the MTD
  d <- mono_data()
  second <- do.call(next_subtrial, d)
  expect_identical(second$step, "2")
  expect_identical(c(second$mono_mtd, second$mono_obd, second$start),
                   c(4L, 3L, 3L))
  expect_identical(path(second), c("A3B1", "A3B2", "A4B2"))

  # One level below when the OBD is the MTD
  d$n_resp[4L, 1L] <- 9
  same <- do.call(next_subtrial, d)
  expect_identical(c(same$mono_mtd, same$mono_obd, same$start), c(4L, 4L, 3L))

  # The lowest level when asked for
  low <- do.call(next_subtrial, c(d, list(comb_start = "lowest")))
  expect_identical(low$start, 1L)
  expect_identical(path(low), c("A1B1", "A1B2", "A2B2", "A3B2", "A4B2"))
})

test_that("the first combination decides between steps 3 and 3'", {
  d <- mono_data()
  d$n_pts[3:4, 2:3] <- c(6, 0, 12, 3)
  d$n_tox[3:4, 2:3] <- c(1, 0, 3, 2)
  d$n_resp[3:4, 2:3] <- c(3, 0, 7, 2)
  # A3B1 has 1 DLT in 6 patients, below lambda1: higher levels of drug A
  up <- do.call(next_subtrial, d)
  expect_identical(up$step, "3")
  expect_identical(path(up), "A4B1")

  # 3 DLTs in 6 patients: lower levels of drug A
  d$n_tox[3L, 2L] <- 3
  down <- do.call(next_subtrial, d)
  expect_identical(down$step, "3'")
  expect_identical(path(down), c("A2B1", "A2B2"))

  # and again below when A2B1 is not safe either
  d$n_pts[2L, 2L] <- 6
  d$n_tox[2L, 2L] <- 2
  expect_identical(path(do.call(next_subtrial, d)), c("A1B1", "A1B2"))

  # The search ends when it is
  d$n_tox[2L, 2L] <- 1
  end <- do.call(next_subtrial, d)
  expect_identical(end$status, "stop")
  expect_identical(end$stop_reason, "completed")
  expect_identical(nrow(end$subtrial), 0L)
})

test_that("the trial ends when drug A alone has no OBD", {
  d <- mono_data()
  d$n_tox[, 1L] <- d$n_pts[, 1L]
  end <- do.call(next_subtrial, d)
  expect_identical(end$status, "stop")
  expect_identical(end$stop_reason, "no_monotherapy_obd")
  expect_true(is.na(end$mono_obd))
})

test_that("invalid input is rejected", {
  d <- mono_data()
  bad <- d
  bad$n_tox[1L, 1L] <- 4
  expect_error(do.call(next_subtrial, bad), "must not exceed the patients")
  bad <- d
  bad$n_pts[1L, 1L] <- 0
  expect_error(do.call(next_subtrial, bad), "lowest level")
  three <- lapply(d, function(m) array(m, c(2L, 2L, 3L)))
  expect_error(do.call(next_subtrial, three), "one\\s+trial")
})
