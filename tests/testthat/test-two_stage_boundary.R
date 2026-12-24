null <- c(0.10, 0.15, 0.30, 0.45)
alternative <- c(0.05, 0.45, 0.15, 0.35)

test_that("the boundaries of Takeda et al. (2026) are found", {
  b <- two_stage_boundary(null, alternative, looks = c(18, 24, 30, 36))
  expect_s3_class(b, "two_stage_boundary")
  expect_equal(b$boundary, two_stage_limits("Table S4"))
  # Type I error rate, power and expected numbers of patients of these
  # boundaries, values from an independent Python program.
  expect_equal(unname(b$oc[, "reject"]),
               c(0.09855996687040268, 0.9784500794302453), tolerance = 1e-10)
  expect_equal(unname(b$oc[, "mean_n"]),
               c(23.53473919944001, 20.956382906408365), tolerance = 1e-10)

  # With looks at 24 to 48 patients the published boundaries, found by
  # simulation, differ at one place only.
  b <- two_stage_boundary(null, alternative)
  published <- two_stage_limits()
  published$efficacy_tox[2L] <- 9
  expect_equal(b$boundary, published)
  expect_lte(b$oc["h0", "reject"], 0.10)
})

test_that("the search returns the best design of the grids", {
  # An exhaustive search written in Python over the same grids.
  b <- two_stage_boundary(
    h0 = c(0.283, 0.098, 0.269, 0.350), h1 = c(0.142, 0.298, 0.134, 0.426),
    looks = c(10, 20, 30, 35), type1_error = 0.20,
    lambda = seq(0.10, 0.95, by = 0.05), gamma = seq(0.2, 1, by = 0.2),
    eta = c(0.25, 0.5, 1, 1.5, 2, 2.5, 3)
  )
  expect_equal(c(b$lambda, b$gamma, b$eta), c(0.45, 0.4, 0.5))
  expect_equal(
    b$boundary,
    data.frame(n = c(10, 20, 30, 35), futility_resp = c(2, 6, 10, 13),
               futility_tox = c(7, 12, 18, 20),
               efficacy_resp = c(5, 9, 12, 14),
               efficacy_tox = c(4, 10, 16, 19))
  )
  expect_equal(unname(b$oc[, "reject"]),
               c(0.18451333412612383, 0.742164149887001), tolerance = 1e-10)
  expect_equal(unname(b$oc[, "mean_n"]),
               c(17.307348581322675, 16.893242037195574), tolerance = 1e-10)
})

test_that("a single look leaves a fixed design", {
  b <- two_stage_boundary(null, alternative, looks = 30)
  expect_equal(nrow(b$boundary), 1L)
  # Every number of responses or DLTs ends the study one way or the other.
  expect_equal(b$boundary$efficacy_resp, b$boundary$futility_resp + 1)
  expect_equal(b$boundary$efficacy_tox, b$boundary$futility_tox - 1)
  expect_equal(unname(b$oc[, "mean_n"]), c(30, 30))
  expect_equal(unname(b$oc[, "early_efficacy"]), c(0, 0))
})

test_that("invalid inputs are rejected", {
  expect_error(two_stage_boundary(c(0.1, 0.2, 0.3), alternative), "h0")
  expect_error(two_stage_boundary(null, c(0.1, 0.2, 0.3, 0.3)), "h1")
  expect_error(two_stage_boundary(alternative, null), "higher response rate")
  expect_error(two_stage_boundary(c(0, 0, 0.3, 0.7), alternative), "h0")
  expect_error(two_stage_boundary(null, alternative, prior = c(1, 1, 1)),
               "prior")
  expect_error(two_stage_boundary(null, alternative, prior = c(1, 1, 0, 0)),
               "prior")
  expect_error(two_stage_boundary(null, alternative, looks = c(24, 18)),
               "looks")
  expect_error(two_stage_boundary(null, alternative, type1_error = 0),
               "type1_error")
  expect_error(two_stage_boundary(null, alternative, lambda = 1.5), "lambda")
  expect_error(two_stage_boundary(null, alternative, eta = -1), "eta")
  expect_error(
    two_stage_boundary(null, alternative, type1_error = 0.001,
                       lambda = 0.1, gamma = 1, eta = 0.1),
    "keeps the type I"
  )
})
