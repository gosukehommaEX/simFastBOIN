test_that("sim_iboin_et agrees with an independent implementation", {
  # Expected values from an implementation of the rules in Python run on R's
  # uniform stream for the same seed
  oc <- zhao_oc(n_trials = 1000, seed = 11)
  expect_s3_class(oc, "boin_et_oc")
  expect_identical(oc$design, "J-iBOIN-ET")
  expect_equal(unname(oc$sel_percent), c(2.3, 18.8, 36.0, 3.4, 0.1),
               tolerance = 1e-10)
  expect_equal(oc$percent_no_obd, 39.4, tolerance = 1e-10)
  expect_equal(unname(oc$n_pts_dose), c(4.242, 9.564, 10.752, 1.044, 0.027),
               tolerance = 1e-10)

  oc <- zhao_oc(9, n_trials = 1000, seed = 12, method = "marginal",
                robust = TRUE, cutoff_eli_resp = 0.99)
  expect_identical(oc$design, "M-iBOIN-ET")
  expect_equal(unname(oc$sel_percent), c(0.3, 4.1, 13.9, 26.5, 31.6),
               tolerance = 1e-10)
  expect_equal(oc$percent_no_obd, 23.6, tolerance = 1e-10)

  # A prior effective sample size per dose, an early end and another start
  oc <- zhao_oc(6, n_trials = 1000, seed = 13, prior_ess = c(0, 3, 6, 9, 0),
                cutoff_eli_resp = 0.99, n_earlystop = 15, resp_cor = 0,
                start_dose = 2, min_obd_sample = 1)
  expect_equal(unname(oc$sel_percent), c(0.1, 21.7, 29.8, 38.5, 3.9),
               tolerance = 1e-10)
  expect_equal(oc$percent_no_obd, 6, tolerance = 1e-10)
  expect_equal(unname(oc$n_tox_dose), c(0.017, 0.469, 1.554, 2.541, 0.441),
               tolerance = 1e-10)
})

test_that("without prior information the result is that of BOIN-ET", {
  sc <- zhao_scenario(1)
  new <- zhao_oc(prior_ess = 0, n_trials = 400, min_obd_sample = 1, seed = 6)
  ref <- sim_boin_et(
    0.30, 0.50, sc$p_true, sc$p_resp, 10, 3, n_trials = 400,
    cutoff_eli = 0.90, cutoff_eli_resp = 0.90, p_eli_resp = 0.50, seed = 6
  )
  same <- c("sel_percent", "percent_no_obd", "percent_early_stop",
            "n_pts_dose", "n_tox_dose", "n_resp_dose", "stop_reason_percent")
  expect_equal(new[same], ref[same])
})

test_that("the boundaries of every dose are kept and printed", {
  oc <- zhao_oc(n_trials = 50, prior_ess = c(5, 5, 5, 3, 3))
  expect_s3_class(oc$boundary, "iboin_et_boundary")
  expect_false(any(c("lambda1", "lambda2", "eta1") %in% names(oc)))

  out <- capture.output(print(oc))
  expect_true(any(grepl("J-iBOIN-ET operating characteristics", out,
                        fixed = TRUE)))
  expect_true(any(grepl("by dose and number of patients", out,
                        fixed = TRUE)))
  expect_true(any(grepl("prior ESS            : 5, 5, 5, 3, 3$", out)))
  expect_false(any(grepl("lambda1", out, fixed = TRUE)))
  expect_output(print(zhao_oc(n_trials = 20, robust = TRUE)),
                "5, 5, 5, 0, 0 (robust prior)", fixed = TRUE)
})

test_that("the trials are kept and the OBD follows from them", {
  oc <- zhao_oc(n_trials = 200, keep_trials = TRUE, seed = 8)
  expect_s3_class(oc$trials, "boin_et_trials")
  expect_length(oc$obd, 200L)
  expect_equal(mean(is.na(oc$obd)) * 100, oc$percent_no_obd)
  chosen <- which(!is.na(oc$obd))
  expect_gte(min(oc$trials$n_pts[cbind(chosen, oc$obd[chosen])]), 6)
})

test_that("the result enters the tables of several designs", {
  res <- oc_results(list(zhao_oc(n_trials = 50)))
  expect_true("J-iBOIN-ET" %in% as.character(res$design))
})

test_that("sim_iboin_et rejects invalid input", {
  expect_error(zhao_oc(est_method = "multi_iso"), "should be one of")
  expect_error(zhao_oc(keep_trials = NA), "keep_trials")
  expect_error(zhao_oc(n_trials = 10, min_obd_sample = 0), "min_obd_sample")
  expect_message(
    expect_message(zhao_oc(n_trials = 10, verbose = TRUE), "Simulating"),
    "Selecting"
  )
})
