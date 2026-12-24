test_that("iboin_et_simulate agrees with an independent implementation", {
  # Expected averages from an implementation of the rules in Python run on
  # R's uniform stream for the same seed
  trials <- zhao_trials(n_trials = 1000, seed = 11)
  expect_s3_class(trials, "boin_et_trials")
  expect_identical(trials$design, "J-iBOIN-ET")
  expect_equal(unname(colMeans(trials$n_pts)),
               c(4.242, 9.564, 10.752, 1.044, 0.027), tolerance = 1e-10)
  expect_equal(unname(colMeans(trials$n_tox)),
               c(0.211, 1.411, 3.269, 0.481, 0.019), tolerance = 1e-10)
  expect_equal(unname(colMeans(trials$n_resp)),
               c(0.807, 3.288, 5.411, 0.610, 0.025), tolerance = 1e-10)

  trials <- zhao_trials(9, n_trials = 1000, seed = 12, method = "marginal",
                        robust = TRUE, cutoff_eli_resp = 0.99)
  expect_identical(trials$design, "M-iBOIN-ET")
  expect_equal(unname(colMeans(trials$n_pts)),
               c(3.243, 5.481, 7.767, 6.741, 6.141), tolerance = 1e-10)
  expect_equal(unname(colMeans(trials$n_resp)),
               c(0.160, 0.553, 1.555, 2.341, 3.155), tolerance = 1e-10)
})

test_that("without prior information the trials are those of BOIN-ET", {
  sc <- zhao_scenario(1)
  for (method in c("joint", "marginal")) {
    for (type in c("copula", "binary")) {
      new <- zhao_trials(prior_ess = 0, method = method, n_trials = 300,
                         resp_cor_type = type, n_earlystop = 15, seed = 5)
      ref <- boin_et_simulate(
        0.30, 0.50, sc$p_true, sc$p_resp, 10, 3, n_trials = 300,
        n_earlystop = 15, cutoff_eli = 0.90, cutoff_eli_resp = 0.90,
        p_eli_resp = 0.50, resp_cor_type = type, seed = 5
      )
      same <- c("n_pts", "n_tox", "n_resp", "cohorts_used", "stop_reason",
                "early_stop")
      expect_identical(new[same], ref[same])
    }
  }
})

test_that("the exclusion rules default to those of the article", {
  trials <- zhao_trials(n_trials = 10)
  expect_equal(trials$settings$cutoff_eli, 0.90)
  expect_equal(trials$settings$cutoff_eli_resp, 0.90)
  expect_equal(trials$settings$p_eli, 0.30)
  expect_equal(trials$settings$p_eli_resp, 0.50)
  expect_s3_class(trials$boundary, "iboin_et_boundary")
  expect_output(print(trials), "Simulated J-iBOIN-ET trials")
})

test_that("the seed of the session is restored", {
  set.seed(1)
  before <- .Random.seed
  a <- zhao_trials(n_trials = 20, seed = 3)
  expect_identical(.Random.seed, before)
  expect_identical(zhao_trials(n_trials = 20, seed = 3), a)
})

test_that("iboin_et_simulate rejects invalid input", {
  expect_error(zhao_trials(p_resp = c(0.1, 0.2)), "p_resp")
  expect_error(zhao_trials(skeleton = c(0.1, 0.2)), "skeleton")
  expect_error(zhao_trials(start_dose = 6), "start_dose")
  expect_error(zhao_trials(n_trials = 0), "n_trials")
  expect_error(zhao_trials(cutoff_eli_resp = 1.2), "cutoff_eli_resp")
  expect_error(zhao_trials(resp_cor = 1), "resp_cor")
  expect_error(zhao_trials(method = "both"), "should be one of")
})
