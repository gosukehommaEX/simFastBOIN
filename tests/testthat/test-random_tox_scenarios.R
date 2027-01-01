nearest <- function(p, target) {
  apply(abs(p - target), 1, which.min)
}

test_that("the scenarios have the distribution of an independent program", {
  # Averages of literal programs of the articles in Python
  # (Validation/random_scenarios/fixture.py).
  fx <- utils::read.csv(test_path("fixtures", "random_scenarios.csv"),
                        stringsAsFactors = FALSE)
  n <- 20000
  sets <- list(
    uniform_J5 = random_tox_scenarios(5 * n, 5, 0.30),
    uniform_J6_distance = random_tox_scenarios(6 * n, 6, 0.25,
                                               max_distance = 0.05),
    uniform_J5_steps = random_tox_scenarios(5 * n, 5, 0.30,
                                            max_distance = 0.05,
                                            step_range = c(0.05, 0.30)),
    probit_J6 = random_tox_scenarios(6 * n, 6, 0.25, "probit",
                                     mu = c(0.5, 0.35))
  )
  for (nm in names(sets)) {
    z <- fx[fx$set == nm, ]
    ours <- mapply(function(k, value) {
      mean(sets[[nm]]$p_true[sets[[nm]]$mtd == k,
                             as.integer(sub("p", "", value))])
    }, z$position, z$value)
    expect_lt(max(abs(ours - z$mean) / (z$sd * sqrt(2 / n))), 5)
  }
})

test_that("every scenario has the wanted MTD", {
  for (method in c("uniform", "probit")) {
    x <- random_tox_scenarios(3000, 4, 0.25, method)
    expect_s3_class(x, "random_scenarios")
    expect_identical(dim(x$p_true), c(3000L, 4L))
    expect_true(all(x$p_true > 0 & x$p_true < 1))
    expect_false(any(apply(x$p_true, 1, is.unsorted)))
    expect_identical(x$mtd, rep(1:4, 750))
    expect_identical(nearest(x$p_true, 0.25), x$mtd)
    expect_null(x$p_resp)
    expect_null(x$obd)
  }
  x <- random_tox_scenarios(1000, 6, 0.30, mtd = c(2, 5), balanced = FALSE)
  expect_identical(sort(unique(x$mtd)), c(2L, 5L))
  expect_false(sum(x$mtd == 2) == 500L)
  expect_identical(nearest(x$p_true, 0.30), x$mtd)
})

test_that("the conditions of the uniform method hold", {
  x <- random_tox_scenarios(2000, 5, 0.30, max_distance = 0.02)
  at <- cbind(seq_len(2000), x$mtd)
  expect_lte(max(abs(x$p_true[at] - 0.30)), 0.02)
  x <- random_tox_scenarios(2000, 5, 0.30, max_distance = 0.05,
                            step_range = c(0.05, 0.30))
  expect_lte(max(abs(x$p_true[at] - 0.30)), 0.05)
  steps <- t(apply(cbind(NA, x$p_true, NA), 1, diff))
  steps <- c(steps[at], steps[cbind(seq_len(2000), x$mtd + 1)])
  steps <- steps[!is.na(steps)]
  expect_true(all(steps > 0.05 & steps < 0.30))
  # Few bounds near the target allow such steps.
  expect_error(random_tox_scenarios(1, 5, 0.30, max_distance = 0.001,
                                    step_range = c(0.69, 0.6901), mtd = 3),
               "no scenario with the wanted dose at level 3")
})

test_that("the probit method gives the wanted average step", {
  for (d in c(0.07, 0.15)) {
    x <- random_tox_scenarios(60000, 6, 0.25, "probit", mean_step = d)
    row <- seq_len(60000)
    below <- (x$p_true[cbind(row, x$mtd)] -
                x$p_true[cbind(row, pmax(x$mtd - 1, 1))])[x$mtd > 1]
    above <- (x$p_true[cbind(row, pmin(x$mtd + 1, 6))] -
                x$p_true[cbind(row, x$mtd)])[x$mtd < 6]
    expect_lt(abs(mean(below) - d), 0.002)
    expect_lt(abs(mean(above) - d), 0.002)
  }
  expect_length(x$settings$mu, 2L)
  y <- random_tox_scenarios(60000, 6, 0.25, "probit", mu = x$settings$mu)
  expect_identical(y$p_true, x$p_true)
})

test_that("the seed gives the same scenarios and keeps the random numbers", {
  set.seed(5)
  before <- .Random.seed
  a <- random_tox_scenarios(50, 5, 0.30, seed = 9)
  expect_identical(.Random.seed, before)
  expect_identical(random_tox_scenarios(50, 5, 0.30, seed = 9)$p_true,
                   a$p_true)
  expect_false(identical(random_tox_scenarios(50, 5, 0.30, seed = 8)$p_true,
                         a$p_true))
  b <- random_tox_scenarios(50, 5, 0.30, seed = NULL)
  expect_false(identical(.Random.seed, before))
  set.seed(5)
  expect_identical(random_tox_scenarios(50, 5, 0.30, seed = NULL)$p_true,
                   b$p_true)
  # A session without random numbers so far is left without them.
  after <- .Random.seed
  rm(".Random.seed", envir = globalenv())
  random_tox_scenarios(5, 3, 0.30, seed = 1)
  expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
  assign(".Random.seed", after, envir = globalenv())
})

test_that("wrong arguments of random_tox_scenarios are refused", {
  f <- function(...) {
    args <- list(n_scenarios = 10, n_doses = 5, target = 0.30)
    more <- list(...)
    args[names(more)] <- more
    do.call(random_tox_scenarios, args)
  }
  expect_error(f(n_scenarios = 0), "n_scenarios")
  expect_error(f(n_doses = 1), "n_doses")
  expect_error(f(target = 1), "target")
  expect_error(f(method = "x"), "should be one of")
  expect_error(f(balanced = NA), "balanced")
  expect_error(f(mtd = 6), "'mtd' must hold different dose levels from 1 to 5")
  expect_error(f(mtd = c(2, 2)), "different dose levels")
  expect_error(f(mean_step = 0.1), "are for method = \"probit\"")
  expect_error(f(mu = c(1, 1)), "are for method = \"probit\"")
  expect_error(f(max_distance = 0), "max_distance")
  expect_error(f(step_range = c(0.3, 0.1)), "step_range")
  expect_error(f(method = "probit", step_range = c(0.1, 0.3)),
               "are for method = \"uniform\"")
  expect_error(f(method = "probit", mean_step = 0.9), "'mean_step' must lie")
  expect_error(f(method = "probit", mean_step = 0.1, mu = c(1, 1)), "not both")
  expect_error(f(method = "probit", mu = 1), "two finite numbers")
  expect_error(f(method = "probit", sigma = 1), "two standard deviations")
  expect_error(f(method = "probit", sigma = c(1, 1)), "too large")
})
