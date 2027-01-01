test_that("the scenarios have the distribution of an independent program", {
  # As in test-random_tox_scenarios.R
  fx <- utils::read.csv(test_path("fixtures", "random_scenarios.csv"),
                        stringsAsFactors = FALSE)
  fx <- fx[fx$set == "tox_resp_J5", ]
  n <- 20000
  x <- random_tox_resp_scenarios(5 * n, 5, 0.30, tox_limit = 0.359,
                                 resp_limit = 0.197)
  ours <- mapply(function(k, value) {
    p <- if (startsWith(value, "p")) x$p_true else x$p_resp
    mean(p[x$obd == k, as.integer(substring(value, 2))])
  }, fx$position, fx$value)
  expect_lt(max(abs(ours - fx$mean) / (fx$sd * sqrt(2 / n))), 5)
})

test_that("every scenario satisfies the conditions of the article", {
  x <- random_tox_resp_scenarios(4000, 5, 0.30, 0.25)
  expect_s3_class(x, "random_scenarios")
  expect_identical(x$obd, rep(1:5, 800))
  expect_equal(x$settings$tox_limit, boin_lambda(0.30)$lambda_d)
  expect_equal(x$settings$resp_limit, boin_lambda(0.25)$lambda_e)
  p <- x$p_true
  q <- x$p_resp
  expect_false(any(apply(p, 1, is.unsorted)))
  expect_identical(apply(abs(p - 0.30), 1, which.min), x$mtd)
  expect_true(all(x$mtd >= x$obd))
  utility <- 100 * q * (1 - p) + 60 * q * p + 40 * (1 - q) * (1 - p)
  expect_identical(apply(utility, 1, which.max), x$obd)
  at <- cbind(seq_len(4000), x$obd)
  expect_true(all(p[at] < x$settings$tox_limit))
  expect_true(all(q[at] > x$settings$resp_limit + 0.05))
  # The true OBD of oc_scenarios() is the same dose.
  few <- as.list(x, which = 1:50)
  truth <- oc_scenarios(few, target = 0.30, tox_limit = x$settings$tox_limit,
                        target_resp = x$settings$resp_limit + 0.05)
  expect_identical(truth$dose[truth$true_obd], x$obd[1:50])
  expect_identical(truth$dose[truth$true_mtd], x$mtd[1:50])
})

test_that("the shape of the response curve follows 'plateau'", {
  x <- random_tox_resp_scenarios(500, 5, 0.30, 0.25, plateau = 1)
  flat <- vapply(seq_len(500), function(s) {
    length(unique(x$p_resp[s, x$obd[s]:5])) == 1L
  }, logical(1))
  expect_true(all(flat))
  x <- random_tox_resp_scenarios(500, 5, 0.30, 0.25, plateau = 0)
  peak <- apply(x$p_resp, 1, which.max)
  expect_true(all(peak >= x$obd))
  expect_true(all(vapply(seq_len(500), function(s) {
    q <- x$p_resp[s, ]
    all(diff(q[seq_len(peak[s])]) > 0) && all(diff(q[peak[s]:5]) < 0)
  }, logical(1))))
})

test_that("the settings and the seed are used", {
  a <- random_tox_resp_scenarios(200, 4, 0.30, 0.25, obd = 2, psi00 = 0,
                                 psi11 = 100, seed = 3)
  expect_true(all(a$obd == 2L))
  # With these scores the utility is 100 times the response probability.
  expect_true(all(a$p_resp[, 2] > a$p_resp[, c(1, 3, 4)]))
  expect_identical(random_tox_resp_scenarios(200, 4, 0.30, 0.25, obd = 2,
                                             psi00 = 0, psi11 = 100,
                                             seed = 3)$p_resp, a$p_resp)
  set.seed(5)
  before <- .Random.seed
  random_tox_resp_scenarios(10, 4, 0.30, 0.25)
  expect_identical(.Random.seed, before)
  b <- random_tox_resp_scenarios(500, 4, 0.30, resp_limit = 0.4,
                                 balanced = FALSE)
  expect_null(b$settings$target_resp)
  expect_true(all(b$p_resp[cbind(1:500, b$obd)] > 0.45))
  expect_false(all(table(b$obd) == 125))
})

test_that("wrong arguments of random_tox_resp_scenarios are refused", {
  f <- function(...) {
    args <- list(n_scenarios = 10, n_doses = 5, target = 0.30,
                 target_resp = 0.25)
    more <- list(...)
    args[names(more)] <- more
    do.call(random_tox_resp_scenarios, args)
  }
  expect_error(random_tox_resp_scenarios(10, 5, 0.30),
               "'target_resp' or 'resp_limit'")
  expect_error(f(n_doses = 1), "n_doses")
  expect_error(f(target = 0.95), "target")
  expect_error(f(target_resp = 0), "target_resp")
  expect_error(f(tox_limit = 2), "tox_limit")
  expect_error(f(resp_limit = 0.95), "resp_limit")
  expect_error(f(psi00 = 101), "psi00")
  expect_error(f(plateau = 2), "plateau")
  expect_error(f(obd = 0), "'obd' must hold different dose levels")
  expect_error(f(balanced = 1), "balanced")
})
