test_that("pop_boundary reproduces Table 1 of Fu, Zhou and Lee (2025)", {
  bd <- pop_boundary(target = 0.25, max_n = 30)
  at <- seq(3, 30, by = 3)
  expect_s3_class(bd, "pop_boundary")
  expect_equal(bd$b_esc[at], c(0, 0, 1, 2, 2, 3, 4, 4, 5, 6))
  expect_equal(bd$b_deesc[at], c(2, 3, 3, 4, 5, 6, 7, 7, 8, 9))
  expect_equal(bd$b_low[at], c(NA, NA, NA, NA, 0, 0, 1, 1, 2, 2))
  expect_equal(bd$b_elim[at], c(3, 5, 6, 7, 8, 9, 11, 12, 13, 14))
})

test_that("the boundaries follow from the predictive Bayes factor", {
  # The factor as a ratio of binomial likelihoods, times e.
  ratio <- function(y, n, target) {
    exp(1) * stats::dbinom(y, n, target) /
      stats::dbinom(y, n, (y + 1) / (n + 2))
  }
  cut <- pop_cutoff(b1 = 0.25, b2 = 0.6, b3 = 0.2)
  bd <- pop_boundary(0.30, 24, cut[["transition"]], cut[["exclusion"]])
  for (n in c(1, 2, 5, 12, 24)) {
    y <- 0:n
    k <- ratio(y, n, 0.30)
    low <- y < 0.30 * n
    expect_equal(which(y <= bd$b_esc[n]), which(k < cut[[1]] & low),
                 info = n)
    expect_equal(which(y >= bd$b_deesc[n]), which(k < cut[[1]] & !low),
                 info = n)
    expect_equal(which(y <= bd$b_low[n]), which(k < cut[[2]] & low),
                 info = n)
    expect_equal(which(y >= bd$b_elim[n]), which(k < cut[[2]] & !low),
                 info = n)
  }
})

test_that("a cutoff of 0 switches the exclusion off", {
  bd <- pop_boundary(0.25, 12, cutoff_exclusion = 0)
  expect_true(all(is.na(bd$b_low)) && all(is.na(bd$b_elim)))
  expect_identical(bd$b_esc, pop_boundary(0.25, 12)$b_esc)
})

test_that("as.data.frame gives one row per number of patients", {
  bd <- pop_boundary(0.25, 9)
  tab <- as.data.frame(bd)
  expect_identical(names(tab),
                   c("n_pts", "escalate_if_dlt_leq", "deescalate_if_dlt_geq",
                     "exclude_below_if_dlt_leq", "exclude_above_if_dlt_geq"))
  expect_identical(tab$n_pts, 1:9)
  expect_identical(tab$exclude_above_if_dlt_geq, bd$b_elim)
})

test_that("invalid arguments are rejected", {
  expect_error(pop_boundary(1.2, 9), "strictly between")
  expect_error(pop_boundary(0.25, 0), "at least 1")
  expect_error(pop_boundary(0.25, 9, cutoff_transition = 0), "positive")
  expect_error(pop_boundary(0.25, 9, cutoff_exclusion = -1), "at least 0")
  expect_error(pop_boundary(0.25, 9, 1, 2), "must be below")
})
