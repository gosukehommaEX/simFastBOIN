test_that("sim_pkboin12 summarizes the simulated trials", {
  args <- pkboin12_args("B", n_trials = 300)
  trials <- do.call(pkboin12_simulate, args)
  sel <- pkboin12_select_obd(
    trials$n_pts, trials$n_tox, trials$n_resp, trials$n_tox_resp,
    trials$pk_mean, pk_target = 6000, target = 0.35, target_resp = 0.25,
    pk_excluded = trials$pk_excluded, early_stop = trials$early_stop
  )
  oc <- do.call(sim_pkboin12, c(args, keep_trials = TRUE))
  expect_s3_class(oc, "boin12_oc")
  expect_identical(oc$design, "PKBOIN-12")
  expect_identical(oc$obd, sel$obd)
  expect_equal(unname(oc$sel_percent),
               tabulate(sel$obd, nbins = 5L) / 3)
  expect_equal(oc$percent_no_obd, mean(is.na(sel$obd)) * 100)
  expect_equal(sum(oc$sel_percent) + oc$percent_no_obd, 100)
  expect_equal(oc$n_pts_dose, colMeans(trials$n_pts))
  expect_equal(oc$stop_reason_percent[["low_exposure"]],
               mean(trials$stop_reason == "low_exposure") * 100)
  expect_equal(sum(oc$stop_reason_percent), 100)
  expect_equal(oc$pk_true, args$pk_true)
  expect_equal(oc$pk_target, 6000)
  expect_equal(oc$pk_cut, 5400)
  expect_identical(oc$pk_min_rule, "closest")
  expect_identical(oc$settings$pk_min_rule, "closest")
  expect_null(oc$duration)
})

test_that("the OBD percentages agree with an independent program", {
  fx <- pkboin12_fixture("PKBOIN-12", "A")
  oc <- do.call(sim_pkboin12, pkboin12_args("A"))
  expect_equal(unname(oc$sel_percent),
               tabulate(fx$obd, nbins = 5L) / 60 * 100)
  oc <- do.call(sim_pkboin12,
                c(pkboin12_args("A"), pk_min_rule = "closest_below"))
  expect_equal(unname(oc$sel_percent),
               tabulate(fx$obd_below, nbins = 5L) / 60 * 100)
})

test_that("the messages and the flags work", {
  args <- pkboin12_args("A", n_trials = 5)
  msgs <- capture_messages(do.call(sim_pkboin12, c(args, verbose = TRUE)))
  expect_length(msgs, 2L)
  expect_error(do.call(sim_pkboin12, c(args, keep_trials = NA)),
               "keep_trials")
})

test_that("plots and tables accept the result", {
  oc <- do.call(sim_pkboin12, pkboin12_args("A"))
  expect_type(oc_extract(oc), "list")
})
