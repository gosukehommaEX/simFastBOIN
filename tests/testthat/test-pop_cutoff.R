test_that("the defaults give the cutoffs of Fu, Zhou and Lee (2025)", {
  expect_equal(pop_cutoff(), c(transition = 2.5, exclusion = 5 / 24))
})

test_that("the cutoffs minimize the posterior expected loss", {
  # Losses of a stay, a transition and an exclusion when the dose is the MTD
  # and when it is not. With a Bayes factor k the posterior probability of
  # the MTD is k / (1 + k).
  b1 <- 0.22
  b2 <- 0.62
  b3 <- 0.14
  cut <- pop_cutoff(b1, b2, b3)
  best <- function(k) {
    loss <- c(stay = b2, transition = k * b1 + b3, exclusion = k)
    names(which.min(loss))
  }
  eps <- 1e-6
  expect_identical(best(cut[["transition"]] + eps), "stay")
  expect_identical(best(cut[["transition"]] - eps), "transition")
  expect_identical(best(cut[["exclusion"]] + eps), "transition")
  expect_identical(best(cut[["exclusion"]] - eps), "exclusion")
})

test_that("losses outside the range of the article are rejected", {
  expect_error(pop_cutoff(b1 = 0), "strictly between")
  expect_error(pop_cutoff(b2 = 1), "strictly between")
  expect_error(pop_cutoff(b2 = 0.4, b3 = 0.2), "'b3' must be below half")
  expect_error(pop_cutoff(b1 = 0.6), "'b1' must be below")
  # Above e = 2.718 no result of many patients leads to a stay.
  expect_warning(pop_cutoff(b1 = 0.15), "above e")
})
